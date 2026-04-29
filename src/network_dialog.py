"""Tk dialog for the Network Construction feature.

A single ``tk.Toplevel`` wired by the main GUI's "Network…" button.
Lets the user pick:

* A pathway-output CSV (Step 1 / Discovery / per-source).
* One pathway from that file (dropdown auto-populates on browse).
* A gene → deltaBeta map (CSV/TSV).
* A numeric column inside that map (dropdown auto-populates on browse).
* Whether to include indirect interactions.
* A STRING confidence cutoff.
* The output directory (pre-filled with the active run's
  ``<run>/network/`` folder).

Pressing "Build network" runs ``network_construction.build_network`` in
a worker thread. A live log pane streams ``logging`` records and any
captured stdout/stderr so the user can see exactly what STRING /
Reactome / UniProt / Enrichr are doing in the background.
"""

from __future__ import annotations

import contextlib
import logging
import queue
import threading
import time
import traceback
from pathlib import Path
from typing import Callable

import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from . import network_construction
from . import pipeline

logger = logging.getLogger(__name__)


class _DialogLogHandler(logging.Handler):
    """Tk-side logging handler that pushes formatted records onto a queue.

    Threading: ``emit`` is called from whatever thread did the logging
    (often a worker), so we never touch Tk widgets here. The dialog drains
    the queue from the Tk main thread via ``after()``.
    """

    def __init__(self, q: "queue.Queue[str]") -> None:
        super().__init__()
        self._q = q

    def emit(self, record: logging.LogRecord) -> None:
        try:
            msg = self.format(record)
        except Exception:  # pragma: no cover - never let logging die
            msg = record.getMessage()
        try:
            self._q.put_nowait(msg + "\n")
        except queue.Full:  # pragma: no cover - unbounded queue, defensive
            pass


class _QueueWriter:
    """File-like shim that pushes any write into the log queue verbatim."""

    def __init__(self, q: "queue.Queue[str]") -> None:
        self._q = q

    def write(self, s: str) -> int:
        if s:
            try:
                self._q.put_nowait(s)
            except queue.Full:  # pragma: no cover
                pass
        return len(s)

    def flush(self) -> None:
        return


# Loggers we explicitly route into the dialog log pane. These are the
# modules that do meaningful background work for a network build, so
# pulling their records front-and-center keeps the user informed without
# spamming them with unrelated logs from other Tk widgets.
_TRACKED_LOGGERS: tuple[str, ...] = (
    "src.network_construction",
    "src.network_dialog",
    "src.pipeline",
    "src.build_pathway_df",  # Entrez ID conversion
    "urllib3",
    "requests",
)


class NetworkDialog(tk.Toplevel):
    def __init__(
        self,
        master: tk.Misc,
        *,
        run_dir: Path,
        results_dir: Path,
        events: "queue.Queue[tuple[str, str]] | None" = None,
        log_callback: Callable[[str], None] | None = None,
    ) -> None:
        super().__init__(master)
        self.title("Network Construction")
        self.geometry("900x780")
        self.resizable(True, True)

        self._run_dir = Path(run_dir)
        self._results_dir = Path(results_dir)
        self._events = events
        self._log_callback = log_callback

        self._pathway_file_var = tk.StringVar()
        self._pathway_var = tk.StringVar()
        self._delta_file_var = tk.StringVar()
        self._delta_col_var = tk.StringVar()
        self._indirect_var = tk.BooleanVar(value=False)
        self._normalize_ids_var = tk.BooleanVar(value=True)
        self._verbose_var = tk.BooleanVar(value=False)
        self._network_mode_var = tk.StringVar(value="dual-output")
        self._cutoff_var = tk.DoubleVar(value=0.7)
        self._out_dir_var = tk.StringVar(value=str(self._results_dir / "network"))

        self._pathways: list[network_construction.PathwayRow] = []
        self._worker: threading.Thread | None = None
        self._closing = False

        self._log_queue: "queue.Queue[str]" = queue.Queue()
        self._log_handler = _DialogLogHandler(self._log_queue)
        self._log_handler.setLevel(logging.INFO)
        self._log_handler.setFormatter(
            logging.Formatter(
                "%(asctime)s  %(levelname)-5s  %(name)s — %(message)s",
                datefmt="%H:%M:%S",
            )
        )

        self._build_ui()
        self._prefill_defaults()
        self._attach_log_handler()
        self.protocol("WM_DELETE_WINDOW", self._on_close)
        self.after(80, self._drain_log)
        self._log("Network dialog ready. Pick a pathway file to begin.")

    # ──────────────────────────────────────────────────────────────────
    # UI
    # ──────────────────────────────────────────────────────────────────
    def _build_ui(self) -> None:
        pad = {"padx": 8, "pady": 4}
        body = ttk.Frame(self, padding=12)
        body.grid(row=0, column=0, sticky="nsew")
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)
        body.columnconfigure(1, weight=1)

        ttk.Label(body, text="Source pathway file (Step 1 / Discovery output):").grid(row=0, column=0, sticky="w", **pad)
        ttk.Entry(body, textvariable=self._pathway_file_var).grid(row=0, column=1, sticky="ew", **pad)
        ttk.Button(body, text="Browse…", command=self._browse_pathway_file).grid(row=0, column=2, sticky="e", **pad)

        ttk.Label(body, text="Pathway:").grid(row=1, column=0, sticky="w", **pad)
        self._pathway_combo = ttk.Combobox(
            body, textvariable=self._pathway_var, state="readonly",
        )
        self._pathway_combo.grid(row=1, column=1, columnspan=2, sticky="ew", **pad)

        ttk.Label(body, text="Gene → deltaBeta map (CSV/TSV):").grid(row=2, column=0, sticky="w", **pad)
        ttk.Entry(body, textvariable=self._delta_file_var).grid(row=2, column=1, sticky="ew", **pad)
        ttk.Button(body, text="Browse…", command=self._browse_delta_file).grid(row=2, column=2, sticky="e", **pad)

        ttk.Label(body, text="Annotation column (numeric):").grid(row=3, column=0, sticky="w", **pad)
        self._delta_col_combo = ttk.Combobox(
            body, textvariable=self._delta_col_var, state="readonly",
        )
        self._delta_col_combo.grid(row=3, column=1, columnspan=2, sticky="ew", **pad)

        opts = ttk.Labelframe(body, text="Options", padding=10)
        opts.grid(row=4, column=0, columnspan=3, sticky="ew", **pad)
        opts.columnconfigure(1, weight=1)

        ttk.Checkbutton(
            opts,
            text="Include indirect effects (STRING functional + text-mining channels)",
            variable=self._indirect_var,
        ).grid(row=0, column=0, columnspan=3, sticky="w")

        ttk.Checkbutton(
            opts,
            text="Auto-detect & normalize gene IDs (Entrez / Ensembl / UniProt → HGNC)",
            variable=self._normalize_ids_var,
        ).grid(row=1, column=0, columnspan=3, sticky="w")

        ttk.Checkbutton(
            opts,
            text="Verbose log (DEBUG level)",
            variable=self._verbose_var,
            command=self._toggle_verbose,
        ).grid(row=2, column=0, columnspan=3, sticky="w")

        ttk.Label(opts, text="STRING confidence cutoff (0.0–1.0):").grid(row=3, column=0, sticky="w", pady=(8, 0))
        ttk.Spinbox(
            opts, from_=0.0, to=1.0, increment=0.05, textvariable=self._cutoff_var, width=8,
        ).grid(row=3, column=1, sticky="w", pady=(8, 0))

        ttk.Label(opts, text="Network output mode:").grid(row=4, column=0, sticky="w", pady=(8, 0))
        self._network_mode_combo = ttk.Combobox(
            opts,
            textvariable=self._network_mode_var,
            state="readonly",
            values=("legacy-only", "dual-output", "causal-only"),
            width=18,
        )
        self._network_mode_combo.grid(row=4, column=1, sticky="w", pady=(8, 0))

        ttk.Label(body, text="Output directory:").grid(row=5, column=0, sticky="w", **pad)
        ttk.Entry(body, textvariable=self._out_dir_var).grid(row=5, column=1, sticky="ew", **pad)
        ttk.Button(body, text="Browse…", command=self._browse_out_dir).grid(row=5, column=2, sticky="e", **pad)

        self._status_var = tk.StringVar(value="Ready.")
        ttk.Label(body, textvariable=self._status_var, foreground="#444").grid(
            row=6, column=0, columnspan=3, sticky="w", **pad,
        )

        log_frame = ttk.Labelframe(body, text="Build log", padding=8)
        log_frame.grid(row=7, column=0, columnspan=3, sticky="nsew", **pad)
        log_frame.rowconfigure(0, weight=1)
        log_frame.columnconfigure(0, weight=1)

        self._log_widget = tk.Text(
            log_frame,
            height=14,
            wrap="none",
            font=("Monospace", 9),
            background="#1e1e1e",
            foreground="#dcdcdc",
            insertbackground="#dcdcdc",
        )
        self._log_widget.grid(row=0, column=0, sticky="nsew")
        yscroll = ttk.Scrollbar(log_frame, orient="vertical", command=self._log_widget.yview)
        yscroll.grid(row=0, column=1, sticky="ns")
        xscroll = ttk.Scrollbar(log_frame, orient="horizontal", command=self._log_widget.xview)
        xscroll.grid(row=1, column=0, sticky="ew")
        self._log_widget.configure(
            yscrollcommand=yscroll.set, xscrollcommand=xscroll.set, state="disabled",
        )

        self._log_widget.tag_configure("ERROR", foreground="#ff7676")
        self._log_widget.tag_configure("WARNING", foreground="#f0c274")
        self._log_widget.tag_configure("DEBUG", foreground="#7e8a99")

        log_actions = ttk.Frame(log_frame)
        log_actions.grid(row=2, column=0, columnspan=2, sticky="ew", pady=(6, 0))
        log_actions.columnconfigure(0, weight=1)
        ttk.Button(log_actions, text="Clear log", command=self._clear_log).grid(row=0, column=1, sticky="e")

        actions = ttk.Frame(body)
        actions.grid(row=8, column=0, columnspan=3, sticky="ew", pady=(8, 0))
        actions.columnconfigure(0, weight=1)
        ttk.Button(actions, text="Close", command=self._on_close).grid(row=0, column=1, padx=(0, 6))
        self._build_btn = ttk.Button(
            actions, text="Build network", command=self._on_build,
        )
        self._build_btn.grid(row=0, column=2)

        body.rowconfigure(7, weight=1)

    def _prefill_defaults(self) -> None:
        candidates = [
            self._results_dir / "z-scores" / "discovery_pathways.csv",
            self._results_dir / "all-pathways" / "discovery_pathways.csv",
            self._results_dir / "z-scores" / "overlapping_Pathways.csv",
        ]
        for c in candidates:
            if c.is_file():
                self._pathway_file_var.set(str(c))
                self._load_pathways(c)
                break

    # ──────────────────────────────────────────────────────────────────
    # Browsers
    # ──────────────────────────────────────────────────────────────────
    def _browse_pathway_file(self) -> None:
        p = filedialog.askopenfilename(
            title="Select pathway output file",
            filetypes=[("CSV/TSV files", "*.csv *.tsv *.tab"), ("All files", "*.*")],
            initialdir=str(self._results_dir) if self._results_dir.is_dir() else None,
        )
        if not p:
            return
        self._pathway_file_var.set(p)
        self._load_pathways(Path(p))

    def _browse_delta_file(self) -> None:
        p = filedialog.askopenfilename(
            title="Select gene → deltaBeta map",
            filetypes=[("CSV/TSV files", "*.csv *.tsv *.tab"), ("All files", "*.*")],
        )
        if not p:
            return
        self._delta_file_var.set(p)
        self._load_delta_columns(Path(p))

    def _browse_out_dir(self) -> None:
        p = filedialog.askdirectory(title="Select output directory")
        if p:
            self._out_dir_var.set(p)

    # ──────────────────────────────────────────────────────────────────
    # Auto-population helpers
    # ──────────────────────────────────────────────────────────────────
    def _load_pathways(self, file: Path) -> None:
        self._set_status(f"Parsing {file.name} …")
        self._pathway_combo.configure(values=[])
        self._pathway_var.set("")

        def _work() -> None:
            try:
                pathways = network_construction.parse_pathways_from_output(
                    file, normalize_ids=False,
                )
            except Exception as exc:
                self.after(0, lambda: self._set_status(f"Parse failed: {exc}"))
                return
            self.after(0, lambda: self._fill_pathways(pathways))

        threading.Thread(target=_work, daemon=True).start()

    def _fill_pathways(self, pathways: list[network_construction.PathwayRow]) -> None:
        self._pathways = pathways
        names = [p.name for p in pathways]
        self._pathway_combo.configure(values=names)
        if names:
            self._pathway_var.set(names[0])
        self._set_status(f"Loaded {len(names)} pathways.")

    def _load_delta_columns(self, file: Path) -> None:
        try:
            cols = network_construction.detect_numeric_columns(file)
        except Exception as exc:
            self._set_status(f"Failed to read delta map: {exc}")
            cols = []
        self._delta_col_combo.configure(values=cols)
        if cols:
            self._delta_col_var.set(cols[0])
        else:
            self._delta_col_var.set("")

    # ──────────────────────────────────────────────────────────────────
    # Build
    # ──────────────────────────────────────────────────────────────────
    def _on_build(self) -> None:
        if self._worker and self._worker.is_alive():
            messagebox.showinfo("Busy", "A network build is already running.")
            return

        pathway_file = self._pathway_file_var.get().strip()
        pathway_name = self._pathway_var.get().strip()
        delta_file = self._delta_file_var.get().strip()
        annotation_col = self._delta_col_var.get().strip() or None
        out_dir = self._out_dir_var.get().strip()
        if not pathway_file or not Path(pathway_file).is_file():
            messagebox.showerror("Input required", "Select a valid pathway output file.")
            return
        if not pathway_name:
            messagebox.showerror("Input required", "Pick a pathway from the dropdown.")
            return
        if not out_dir:
            messagebox.showerror("Input required", "Pick an output directory.")
            return

        try:
            cutoff = float(self._cutoff_var.get())
        except (TypeError, ValueError):
            cutoff = 0.7
        cutoff = max(0.0, min(1.0, cutoff))

        cfg = network_construction.NetworkConfig.from_env()
        cfg.score_cutoff = cutoff
        cfg.include_indirect = bool(self._indirect_var.get())
        cfg.out_dir = Path(out_dir)
        cfg.network_mode = self._network_mode_var.get().strip() or "dual-output"

        self._build_btn.configure(state="disabled")
        self._set_status("Building network…")
        self._log(
            "── Build started ──  "
            f"pathway={pathway_name!r}  cutoff={cutoff:.2f}  "
            f"indirect={cfg.include_indirect}  out_dir={out_dir}"
        )
        started = time.time()

        def _work() -> None:
            writer = _QueueWriter(self._log_queue)
            try:
                with contextlib.redirect_stdout(writer), contextlib.redirect_stderr(writer):
                    result = pipeline.run_network(
                        pathway_file=pathway_file,
                        pathway_name=pathway_name,
                        deltabeta_file=delta_file or None,
                        annotation_col=annotation_col,
                        out_dir=Path(out_dir),
                        config=cfg,
                    )
            except Exception as exc:
                logger.exception("network build crashed")
                self.after(0, lambda: self._on_finished(None, exc, time.time() - started))
                return
            self.after(0, lambda: self._on_finished(result, None, time.time() - started))

        self._worker = threading.Thread(target=_work, daemon=True)
        self._worker.start()

    def _on_finished(
        self,
        result: "pipeline.StepResult | None",
        exc: Exception | None,
        elapsed_s: float,
    ) -> None:
        self._build_btn.configure(state="normal")
        if exc is not None:
            self._set_status(f"Failed: {exc}")
            self._log(
                f"── Build failed after {elapsed_s:.1f}s ──\n"
                + "".join(traceback.format_exception_only(type(exc), exc))
            )
            messagebox.showerror(
                "Network build failed",
                f"{exc}\n\n{''.join(traceback.format_exception_only(type(exc), exc))}",
            )
            return
        assert result is not None
        if not result.ok:
            self._set_status(f"Failed after {elapsed_s:.1f}s — see logs.")
            self._log(f"── Build returned ok=False after {elapsed_s:.1f}s ──")
            messagebox.showerror(
                "Network build failed",
                "Network construction returned ok=False; see the build log pane.",
            )
            return
        bits = ", ".join(f"{k}={v}" for k, v in result.metrics.items())
        self._set_status(f"OK ({elapsed_s:.1f}s) — {bits}")
        self._log(f"── Build OK in {elapsed_s:.1f}s ──  {bits}")
        for k, v in result.outputs.items():
            self._log(f"  output[{k}] = {v}")
        outputs = "\n".join(f"  {k}: {v}" for k, v in result.outputs.items())
        messagebox.showinfo(
            "Network built",
            f"Network written to:\n\n{outputs}\n\n"
            + (
                "Causal artifacts: `causal_edges.tsv`, `causal_network.mmd`, and `causal_summary.md` "
                "are available when mode is dual-output or causal-only.\n\n"
                if any(k.startswith("causal_") for k in result.outputs)
                else ""
            )
            + (
                "Open ``network.xgmml`` in Cytoscape Desktop "
                "(File → Import → Network from File…)."
                if "xgmml" in result.outputs
                else "Cytoscape XGMML output was skipped in causal-only mode."
            ),
        )

    # ──────────────────────────────────────────────────────────────────
    # Logging plumbing
    # ──────────────────────────────────────────────────────────────────
    def _attach_log_handler(self) -> None:
        """Attach our handler to the root logger only.

        Records from named sub-loggers propagate up to root by default,
        so a single attachment is enough -- attaching the handler to both
        root and the named loggers would emit each record twice. We DO
        bump the named loggers' levels in case some other code path
        raised them above INFO, since a handler can only filter, not
        lower, what records it sees.
        """
        logging.getLogger().addHandler(self._log_handler)
        for name in _TRACKED_LOGGERS:
            lg = logging.getLogger(name)
            if lg.level == logging.NOTSET or lg.level > logging.INFO:
                lg.setLevel(logging.INFO)
            lg.propagate = True

    def _detach_log_handler(self) -> None:
        try:
            logging.getLogger().removeHandler(self._log_handler)
        except Exception:
            pass

    def _toggle_verbose(self) -> None:
        verbose = bool(self._verbose_var.get())
        new_level = logging.DEBUG if verbose else logging.INFO
        self._log_handler.setLevel(new_level)
        for name in _TRACKED_LOGGERS:
            logging.getLogger(name).setLevel(new_level)
        self._log(f"verbose log: {'ON (DEBUG)' if verbose else 'OFF (INFO)'}")

    def _drain_log(self) -> None:
        if self._closing:
            return
        try:
            while True:
                msg = self._log_queue.get_nowait()
                self._append_log_text(msg)
        except queue.Empty:
            pass
        finally:
            try:
                if self.winfo_exists():
                    self.after(80, self._drain_log)
            except tk.TclError:
                pass

    def _append_log_text(self, msg: str) -> None:
        try:
            self._log_widget.configure(state="normal")
            tag = ""
            if "ERROR" in msg or "Traceback" in msg:
                tag = "ERROR"
            elif "WARNING" in msg or "WARN" in msg:
                tag = "WARNING"
            elif "DEBUG" in msg:
                tag = "DEBUG"
            self._log_widget.insert(tk.END, msg, tag)
            self._log_widget.see(tk.END)
            self._log_widget.configure(state="disabled")
        except tk.TclError:
            pass

    def _clear_log(self) -> None:
        try:
            self._log_widget.configure(state="normal")
            self._log_widget.delete("1.0", tk.END)
            self._log_widget.configure(state="disabled")
        except tk.TclError:
            pass

    def _log(self, msg: str) -> None:
        """Push a dialog-side status message into the log queue.

        Dialog-side messages aren't logged through the ``logging``
        machinery so they don't end up duplicated in the parent GUI's
        structured log pane. They're prefixed with ``[network]`` to
        differentiate from records that came in via logging handlers.
        """
        try:
            self._log_queue.put_nowait(f"[network] {msg}\n")
        except queue.Full:
            pass

    # ──────────────────────────────────────────────────────────────────
    # Lifecycle
    # ──────────────────────────────────────────────────────────────────
    def _on_close(self) -> None:
        self._closing = True
        self._detach_log_handler()
        try:
            self.destroy()
        except tk.TclError:
            pass

    # ──────────────────────────────────────────────────────────────────
    # Status helpers
    # ──────────────────────────────────────────────────────────────────
    def _set_status(self, msg: str) -> None:
        self._status_var.set(msg)
        if self._log_callback is not None:
            try:
                self._log_callback(msg + "\n")
            except Exception:
                pass
        if self._events is not None:
            try:
                self._events.put(("structured", f"[network] {msg}\n"))
            except Exception:
                pass
