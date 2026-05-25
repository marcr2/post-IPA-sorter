from __future__ import annotations

import logging
import queue
import threading
import time
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Callable

import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from . import pipeline

GENE_REF_DEFAULT_PATH = Path("input/post-filter-inputs/pathway_df_with_sources.tsv")


@dataclass
class UiStepState:
    label: str
    status: str = "pending"  # pending|running|ok|fail|cancel
    detail: str = ""
    elapsed_s: float = 0.0


class _QueueWriter:
    def __init__(self, q: queue.Queue[tuple[str, str]]):
        self._q = q

    def write(self, s: str) -> int:
        if s:
            self._q.put(("raw", s))
        return len(s)

    def flush(self) -> None:
        return


class GuiApp(tk.Tk):
    def __init__(self) -> None:
        super().__init__()
        self.title("DMP Sorter Pipeline (GUI)")
        self.geometry("1100x720")

        self._events: queue.Queue[tuple[str, str]] = queue.Queue()
        self._worker: threading.Thread | None = None
        self._cancel = threading.Event()
        self._discovery_snapshot: dict[str, str | None] | None = None

        self._csv_paths: list[Path] = []
        self._out_dir = Path("output")
        self._results_dir = Path("output")
        self._last_run_name: str | None = None

        self._discovery_pathway_df: Path | None = None
        self._discovery_gene_ref: Path | None = None
        self._discovery_probe_map: Path | None = None
        self._discovery_beta_matrix: Path | None = None

        self._steps = {
            "step1": UiStepState("Step 1: Intersect pathways"),
            "step2": UiStepState("Step 2: Combined CSV"),
            "discovery": UiStepState("Discovery: Hypergeometric + PubMed (optional co-methylation)"),
        }

        self._build_ui()
        self._install_logging_bridge()
        self._prefill_gene_reference()
        self.after(80, self._drain_events)

    # ──────────────────────────────────────────────────────────────────────
    # UI
    # ──────────────────────────────────────────────────────────────────────
    def _build_ui(self) -> None:
        self.columnconfigure(0, weight=1)
        self.rowconfigure(2, weight=1)

        top = ttk.Frame(self, padding=10)
        top.grid(row=0, column=0, sticky="nsew")
        top.columnconfigure(1, weight=1)

        ttk.Label(top, text="Selected CSV/TSV files (pick 1–3):").grid(row=0, column=0, sticky="w")

        btns = ttk.Frame(top)
        btns.grid(row=0, column=1, sticky="e")
        ttk.Button(btns, text="Add CSV(s)…", command=self._add_csvs).grid(row=0, column=0, padx=(0, 6))
        ttk.Button(btns, text="Remove selected", command=self._remove_selected).grid(row=0, column=1, padx=(0, 6))
        ttk.Button(btns, text="Clear", command=self._clear_csvs).grid(row=0, column=2)

        self._list = tk.Listbox(top, height=5, selectmode=tk.EXTENDED)
        self._list.grid(row=1, column=0, columnspan=2, sticky="nsew", pady=(6, 0))

        controls = ttk.Frame(self, padding=(10, 0, 10, 10))
        controls.grid(row=1, column=0, sticky="nsew")
        controls.columnconfigure(0, weight=1)

        runbox = ttk.Frame(controls)
        runbox.grid(row=0, column=0, sticky="w")
        ttk.Button(runbox, text="Run Step 1", command=lambda: self._start("step1")).grid(row=0, column=0, padx=(0, 6))
        ttk.Button(runbox, text="Run Step 2", command=lambda: self._start("step2")).grid(row=0, column=1, padx=(0, 6))
        ttk.Button(runbox, text="1–2 only", command=lambda: self._start("all")).grid(row=0, column=2, padx=(0, 6))
        ttk.Button(runbox, text="Run All", command=lambda: self._start("all_full")).grid(row=0, column=3, padx=(0, 6))
        ttk.Button(runbox, text="Run Discovery", command=lambda: self._start("discovery")).grid(row=0, column=4, padx=(0, 6))
        ttk.Button(runbox, text="Network…", command=self._open_network_dialog).grid(row=0, column=5, padx=(0, 6))
        ttk.Button(runbox, text="Cancel", command=self._request_cancel).grid(row=0, column=6)

        self._progress = ttk.Progressbar(controls, mode="indeterminate")
        self._progress.grid(row=0, column=1, sticky="e")

        disc = ttk.Labelframe(controls, text="Discovery pipeline inputs (hypergeometric + PubMed)", padding=10)
        disc.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(10, 0))
        disc.columnconfigure(1, weight=1)

        self._entrez_email = tk.StringVar(value="")
        self._entrez_key = tk.StringVar(value="")
        self._results_dir_var = tk.StringVar(value=str(self._results_dir))
        self._disc_pathway_var = tk.StringVar(value="")
        self._disc_gene_ref_var = tk.StringVar(value="")
        self._disc_probe_var = tk.StringVar(value="")
        self._disc_beta_var = tk.StringVar(value="")

        ttk.Label(
            disc,
            text="Filtered pathways CSV (Step 1; auto-filled on Run All):",
        ).grid(row=0, column=0, sticky="w")
        ttk.Entry(disc, textvariable=self._disc_pathway_var).grid(row=0, column=1, sticky="ew", padx=(6, 6))
        pw_btns = ttk.Frame(disc)
        pw_btns.grid(row=0, column=2, sticky="e")
        ttk.Button(pw_btns, text="Browse…", command=self._browse_disc_pathway).grid(row=0, column=0)

        ttk.Label(
            disc,
            text="Gene reference TSV (Pathway + Genes; merged at Discovery):",
        ).grid(row=1, column=0, sticky="w", pady=(6, 0))
        ttk.Entry(disc, textvariable=self._disc_gene_ref_var).grid(
            row=1, column=1, sticky="ew", padx=(6, 6), pady=(6, 0),
        )
        ref_btns = ttk.Frame(disc)
        ref_btns.grid(row=1, column=2, sticky="e", pady=(6, 0))
        ttk.Button(ref_btns, text="Browse…", command=self._browse_disc_gene_ref).grid(row=0, column=0)
        self._build_ref_btn = ttk.Button(
            ref_btns, text="Auto-build…", command=self._build_gene_reference,
        )
        self._build_ref_btn.grid(row=0, column=1, padx=(6, 0))

        ttk.Label(disc, text="Probe→gene map CSV/TSV (Probe, Gene):").grid(row=2, column=0, sticky="w", pady=(6, 0))
        ttk.Entry(disc, textvariable=self._disc_probe_var).grid(row=2, column=1, sticky="ew", padx=(6, 6), pady=(6, 0))
        ttk.Button(disc, text="Browse…", command=self._browse_disc_probe).grid(row=2, column=2, sticky="e", pady=(6, 0))

        ttk.Label(disc, text="Beta matrix (optional CSV/TSV):").grid(row=3, column=0, sticky="w", pady=(6, 0))
        ttk.Entry(disc, textvariable=self._disc_beta_var).grid(row=3, column=1, sticky="ew", padx=(6, 6), pady=(6, 0))
        ttk.Button(disc, text="Browse…", command=self._browse_disc_beta).grid(row=3, column=2, sticky="e", pady=(6, 0))

        ttk.Label(disc, text="Entrez email (recommended):").grid(row=4, column=0, sticky="w", pady=(10, 0))
        ttk.Entry(disc, textvariable=self._entrez_email).grid(row=4, column=1, sticky="ew", padx=(6, 6), pady=(10, 0))
        ttk.Label(disc, text="Entrez API key (optional):").grid(row=5, column=0, sticky="w", pady=(6, 0))
        ttk.Entry(disc, textvariable=self._entrez_key).grid(row=5, column=1, sticky="ew", padx=(6, 6), pady=(6, 0))

        ttk.Label(disc, text="Results directory:").grid(row=6, column=0, sticky="w", pady=(6, 0))
        ttk.Entry(disc, textvariable=self._results_dir_var).grid(row=6, column=1, sticky="ew", padx=(6, 6), pady=(6, 0))
        ttk.Button(disc, text="Browse…", command=self._browse_results_dir).grid(row=6, column=2, sticky="e", pady=(6, 0))

        mid = ttk.PanedWindow(self, orient=tk.HORIZONTAL)
        mid.grid(row=2, column=0, sticky="nsew", padx=10, pady=(0, 10))

        status = ttk.Labelframe(mid, text="Status", padding=10)
        status.columnconfigure(1, weight=1)
        mid.add(status, weight=1)

        self._status_vars: dict[str, tuple[tk.StringVar, tk.StringVar]] = {}
        row = 0
        for key in ("step1", "step2", "discovery"):
            icon_var = tk.StringVar(value="○")
            text_var = tk.StringVar(value=self._steps[key].label)
            self._status_vars[key] = (icon_var, text_var)

            ttk.Label(status, textvariable=icon_var, width=3).grid(row=row, column=0, sticky="w")
            ttk.Label(status, textvariable=text_var).grid(row=row, column=1, sticky="w")
            row += 1

        outbox = ttk.Frame(status)
        outbox.grid(row=row, column=0, columnspan=2, sticky="ew", pady=(10, 0))
        ttk.Button(outbox, text="Open output folder", command=self._open_output_folder).grid(row=0, column=0, sticky="w", padx=(0, 6))
        ttk.Button(outbox, text="Open results folder", command=self._open_results_folder).grid(row=0, column=1, sticky="w")

        logs = ttk.Notebook(mid)
        mid.add(logs, weight=2)

        raw_tab = ttk.Frame(logs, padding=8)
        logs.add(raw_tab, text="Raw log (stdout/stderr)")
        raw_tab.rowconfigure(0, weight=1)
        raw_tab.columnconfigure(0, weight=1)
        self._raw = tk.Text(raw_tab, wrap="word")
        self._raw.grid(row=0, column=0, sticky="nsew")

        struct_tab = ttk.Frame(logs, padding=8)
        logs.add(struct_tab, text="Structured log")
        struct_tab.rowconfigure(0, weight=1)
        struct_tab.columnconfigure(0, weight=1)
        self._structured = tk.Text(struct_tab, wrap="word")
        self._structured.grid(row=0, column=0, sticky="nsew")

        for t in (self._raw, self._structured):
            t.configure(state="disabled")

    # ──────────────────────────────────────────────────────────────────────
    # Logging bridge
    # ──────────────────────────────────────────────────────────────────────
    def _install_logging_bridge(self) -> None:
        handler = _TkQueueLogHandler(self._events)
        handler.setLevel(logging.INFO)

        root = logging.getLogger()
        root.setLevel(logging.INFO)
        root.addHandler(handler)

    # ──────────────────────────────────────────────────────────────────────
    # File selection
    # ──────────────────────────────────────────────────────────────────────
    def _add_csvs(self) -> None:
        paths = filedialog.askopenfilenames(
            title="Select 1 to 3 CSV/TSV files",
            filetypes=[("CSV/TSV files", "*.csv *.tsv *.tab"), ("All files", "*.*")],
        )
        if not paths:
            return
        for p in paths:
            pp = Path(p)
            if pp not in self._csv_paths:
                self._csv_paths.append(pp)
        self._refresh_list()

    def _remove_selected(self) -> None:
        idxs = list(self._list.curselection())
        if not idxs:
            return
        for i in reversed(idxs):
            try:
                del self._csv_paths[i]
            except IndexError:
                pass
        self._refresh_list()

    def _clear_csvs(self) -> None:
        self._csv_paths.clear()
        self._refresh_list()

    def _refresh_list(self) -> None:
        self._list.delete(0, tk.END)
        for p in self._csv_paths:
            self._list.insert(tk.END, str(p))

    def _browse_disc_pathway(self) -> None:
        p = filedialog.askopenfilename(
            title="Select filtered pathways CSV (Step 1 output)",
            filetypes=[("CSV files", "*.csv"), ("TSV files", "*.tsv *.tab"), ("All files", "*.*")],
        )
        if p:
            self._discovery_pathway_df = Path(p)
            self._disc_pathway_var.set(str(self._discovery_pathway_df))

    def _browse_disc_gene_ref(self) -> None:
        p = filedialog.askopenfilename(
            title="Select gene reference TSV (Pathway + Genes)",
            filetypes=[("TSV files", "*.tsv *.tab"), ("All files", "*.*")],
        )
        if p:
            self._discovery_gene_ref = Path(p)
            self._disc_gene_ref_var.set(str(self._discovery_gene_ref.resolve()))

    def _prefill_gene_reference(self) -> None:
        """Prefill the gene-reference field if a default TSV already exists."""
        if self._disc_gene_ref_var.get().strip():
            return
        resolved = pipeline.resolve_gene_reference_path()
        if resolved is not None:
            self._disc_gene_ref_var.set(str(resolved.resolve()))
            self._discovery_gene_ref = resolved.resolve()

    def _build_gene_reference(self) -> None:
        """Run src.build_gene_reference in a worker thread and auto-fill the field."""
        if self._worker and self._worker.is_alive():
            messagebox.showinfo("Busy", "A run is already in progress.")
            return

        ipa_paths = [Path(p) for p in self._csv_paths]

        self._cancel.clear()
        self._progress.start(12)
        self._build_ref_btn.configure(state="disabled")

        def _work() -> None:
            try:
                from .build_gene_reference import (
                    GENE_REFERENCE_PATH,
                    build_gene_reference,
                )

                if ipa_paths:
                    self._events.put(
                        (
                            "structured",
                            "[info] Auto-building gene reference from "
                            f"{len(ipa_paths)} selected IPA CSV(s) → "
                            f"{GENE_REFERENCE_PATH}\n",
                        )
                    )
                else:
                    self._events.put(
                        (
                            "structured",
                            f"[info] Auto-building gene reference → {GENE_REFERENCE_PATH}\n",
                        )
                    )
                out = build_gene_reference(
                    out_path=GENE_REFERENCE_PATH,
                    ipa_paths=ipa_paths or None,
                )
                resolved = Path(out).resolve()
                self._events.put(("ui", f"disc_gene_ref|{resolved}"))
                self._events.put(("structured", f"[ok] Built gene reference: {resolved}\n"))
            except FileNotFoundError as exc:
                self._events.put(
                    (
                        "structured",
                        "[error] Auto-build could not find a pathway source:\n"
                        f"{exc}\n",
                    )
                )
            except Exception as exc:  # noqa: BLE001
                self._events.put(
                    ("structured", f"[error] Gene reference build failed: {exc}\n")
                )
            finally:
                self._events.put(("ui", "build_ref_done"))
                self._events.put(("ui", "run_finished"))

        self._worker = threading.Thread(target=_work, daemon=True)
        self._worker.start()

    def _browse_disc_probe(self) -> None:
        p = filedialog.askopenfilename(
            title="Select probe→gene map (CSV/TSV)",
            filetypes=[
                ("CSV/TSV files", "*.csv *.tsv *.tab"),
                ("All files", "*.*"),
            ],
        )
        if p:
            self._discovery_probe_map = Path(p)
            self._disc_probe_var.set(str(self._discovery_probe_map))

    def _browse_disc_beta(self) -> None:
        p = filedialog.askopenfilename(
            title="Select beta matrix (optional)",
            filetypes=[("CSV/TSV files", "*.csv *.tsv *.tab"), ("All files", "*.*")],
        )
        if p:
            self._discovery_beta_matrix = Path(p)
            self._disc_beta_var.set(str(self._discovery_beta_matrix))

    def _browse_results_dir(self) -> None:
        p = filedialog.askdirectory(title="Select results directory")
        if p:
            self._results_dir = Path(p)
            self._results_dir_var.set(str(self._results_dir))

    # ──────────────────────────────────────────────────────────────────────
    # Actions
    # ──────────────────────────────────────────────────────────────────────
    def _new_run_name(self, analysis_tag: str) -> str:
        ts = datetime.now().strftime("%Y-%m-%d_%H%M%S_%f")
        safe_tag = analysis_tag.strip().replace(" ", "-").replace("/", "-")
        return f"{ts}_{safe_tag}"

    def _prepare_run_dirs(self, which: str) -> None:
        analysis_tag = {
            "step1": "1",
            "step2": "2",
            "all": "all",
            "all_full": "all",
            "discovery": "discovery-only",
        }.get(which, which)

        run_name = self._new_run_name(analysis_tag)
        self._last_run_name = run_name

        # Step 1/2 and Discovery share one run folder under output/.
        self._out_dir = Path("output") / run_name
        self._results_dir = self._out_dir

        # Ensure folders + per-branch subfolders exist up-front so
        # "Open folder" works immediately and outputs land deterministically.
        self._out_dir.mkdir(parents=True, exist_ok=True)
        for branch in ("z-scores", "all-pathways"):
            (self._out_dir / branch).mkdir(parents=True, exist_ok=True)
        self._results_dir_var.set(str(self._results_dir))

    def _start(self, which: str) -> None:
        if self._worker and self._worker.is_alive():
            messagebox.showinfo("Busy", "A run is already in progress.")
            return

        if which in ("step1", "step2", "all", "all_full"):
            if not 1 <= len(self._csv_paths) <= 3:
                messagebox.showerror("Input required", "Please select 1 to 3 CSV/TSV files first.")
                return
        self._discovery_snapshot = None
        if which == "discovery":
            if not self._disc_pathway_var.get().strip():
                messagebox.showerror("Input required", "Please select a pathway TSV for the Discovery pipeline.")
                return
            if not self._disc_probe_var.get().strip():
                messagebox.showerror("Input required", "Please select a probe→gene map TSV for the Discovery pipeline.")
                return

        # Important: prepare per-run directories before snapshotting discovery settings.
        # Otherwise Discovery may write into the base output folder rather than the run folder.
        self._prepare_run_dirs(which)

        if which == "all_full":
            pr = self._disc_probe_var.get().strip()
            if not pr:
                if not messagebox.askokcancel(
                    "Run All",
                    "Probe→gene map is not set.\n\n"
                    "Run All will run steps 1–2 only (no Discovery).\n\n"
                    "Continue?",
                ):
                    return
            # Pathway TSV input is auto-built per-branch by Step 2; the GUI
            # field is only used as a fallback for the manual Discovery button.
            self._discovery_snapshot = {
                "pathway": self._disc_pathway_var.get().strip(),
                "probe": pr,
                "beta": self._disc_beta_var.get().strip() or None,
                "gene_reference": self._disc_gene_ref_var.get().strip()
                or str(pipeline.resolve_gene_reference_path() or ""),
                "results_dir": str(self._results_dir),
                "entrez_email": self._entrez_email.get().strip() or None,
                "entrez_api_key": self._entrez_key.get().strip() or None,
            }
        self._cancel.clear()
        self._set_steps_pending()
        self._progress.start(12)

        self._worker = threading.Thread(target=self._run_worker, args=(which,), daemon=True)
        self._worker.start()

    def _request_cancel(self) -> None:
        self._cancel.set()
        self._events.put(("structured", "[cancel] Cancellation requested. Current step will finish, then stop.\n"))

    def _push_discovery_input_path_if_present(self) -> None:
        """After Step 1, set the filtered-pathways field (not the gene reference).

        Multi-input runs use ``overlapping_Pathways.csv``; single-input runs use
        the lone ``<file_label>_Pathways.csv``. Run All runs Discovery on both
        branches using these Step-1 outputs plus the gene reference TSV.
        """
        pin = pipeline.resolve_branch_discovery_input(
            self._out_dir, "z-scores", list(self._csv_paths),
        ).resolve()
        if not pin.is_file():
            return
        self._events.put(("ui", f"disc_pathway|{pin}"))
        self._events.put(
            (
                "structured",
                f"[info] Step 1 pathways for Discovery: {pin}\n",
            )
        )
        if self._discovery_snapshot is not None:
            self._discovery_snapshot["pathway"] = str(pin)

    def _run_worker(self, which: str) -> None:
        try:
            if which == "step1":
                self._run_step("step1", lambda: pipeline.run_step1(self._csv_paths, self._out_dir))
                if self._steps["step1"].status == "ok":
                    self._push_discovery_input_path_if_present()
            elif which == "step2":
                self._run_step(
                    "step2",
                    lambda: pipeline.run_step2(
                        self._csv_paths,
                        self._out_dir,
                    ),
                )
                if self._steps["step2"].status == "ok":
                    self._push_discovery_input_path_if_present()
            elif which == "discovery":
                results_dir = Path(self._results_dir_var.get().strip() or "results")
                beta = self._disc_beta_var.get().strip() or None
                self._run_step(
                    "discovery",
                    lambda: pipeline.run_discovery(
                        pathway_df_path=self._disc_pathway_var.get().strip(),
                        probe_gene_map_path=self._disc_probe_var.get().strip(),
                        beta_matrix_path=beta,
                        results_dir=results_dir,
                        gene_reference_path=self._disc_gene_ref_var.get().strip() or None,
                        entrez_email=self._entrez_email.get().strip() or None,
                        entrez_api_key=self._entrez_key.get().strip() or None,
                    ),
                )
            elif which == "all":
                for key, fn in (
                    ("step1", lambda: pipeline.run_step1(self._csv_paths, self._out_dir)),
                    (
                        "step2",
                        lambda: pipeline.run_step2(
                            self._csv_paths,
                            self._out_dir,
                        ),
                    ),
                ):
                    if self._cancel.is_set():
                        self._mark_cancelled_remaining(from_step=key)
                        return
                    self._run_step(key, fn)
                    if not self._steps[key].status == "ok":
                        return
                    if key == "step2":
                        self._push_discovery_input_path_if_present()
            elif which == "all_full":
                for key, fn in (
                    ("step1", lambda: pipeline.run_step1(self._csv_paths, self._out_dir)),
                    (
                        "step2",
                        lambda: pipeline.run_step2(
                            self._csv_paths,
                            self._out_dir,
                        ),
                    ),
                ):
                    if self._cancel.is_set():
                        self._mark_cancelled_remaining(from_step=key)
                        return
                    self._run_step(key, fn)
                    if not self._steps[key].status == "ok":
                        self._mark_discovery_skipped_if_pending()
                        return
                    if key == "step2":
                        self._push_discovery_input_path_if_present()
                if self._cancel.is_set():
                    self._set_step_status("discovery", "skip", "cancelled before Discovery")
                    return
                snap = self._discovery_snapshot or {}
                pr = snap.get("probe", "") or ""
                if pr.strip():
                    self._run_branched_discovery(snap)
                else:
                    self._events.put(
                        (
                            "structured",
                            "[info] Discovery skipped: set probe→gene map, "
                            "then use Run All again or Run Discovery.\n",
                        )
                    )
                    self._set_step_status(
                        "discovery",
                        "skip",
                        "skipped (set probe→gene map for Discovery)",
                    )
            else:
                self._events.put(("structured", f"[error] Unknown action: {which}\n"))
        finally:
            self._discovery_snapshot = None
            self._events.put(("ui", "run_finished"))

    def _run_branched_discovery(self, snap: dict[str, str | None]) -> None:
        """Run the discovery pipeline once per branch (z-scores → Pi, all-pathways → q).

        Each branch reads its Step-1 output: ``overlapping_Pathways.csv`` for
        multi-input runs, or the lone ``<file_label>_Pathways.csv`` for single
        input. Outputs are written into the matching ``results_dir/<branch>/``
        as ``discovery_pathways.csv``.
        """
        out_dir = self._out_dir
        base_results = Path((snap.get("results_dir") or "output").strip())
        beta = snap.get("beta")
        beta = beta.strip() if isinstance(beta, str) and beta.strip() else None
        probe = (snap.get("probe") or "").strip()
        gene_reference = (snap.get("gene_reference") or "").strip() or None
        if gene_reference:
            self._events.put(
                (
                    "structured",
                    f"[info] Gene reference for merge: {gene_reference}\n",
                )
            )
        else:
            self._events.put(
                (
                    "structured",
                    "[warn] No gene reference set — Discovery needs "
                    f"a TSV under {pipeline.GENE_REFERENCE_DIR} or use Auto-build…\n",
                )
            )

        branches: tuple[tuple[str, str], ...] = (
            ("z-scores", "pi"),
            ("all-pathways", "q"),
        )

        any_ran = False
        any_failed = False
        for branch, ranking_mode in branches:
            if self._cancel.is_set():
                self._set_step_status(
                    "discovery", "cancel", f"cancelled before {branch}",
                )
                return

            disc_input = pipeline.resolve_branch_discovery_input(
                out_dir, branch, list(self._csv_paths),
            ).resolve()
            if not disc_input.is_file():
                self._events.put(
                    (
                        "structured",
                        f"[info] Discovery skipped for {branch} — "
                        f"missing {disc_input}.\n",
                    )
                )
                continue

            results_dir = base_results / branch
            self._events.put(
                (
                    "structured",
                    f"[info] Discovery ({branch}, ranking={ranking_mode})\n"
                    f"       pathways: {disc_input}\n"
                    f"       → {results_dir}/discovery_pathways.csv\n",
                )
            )
            self._run_step(
                "discovery",
                lambda d=disc_input, rd=results_dir, rm=ranking_mode: pipeline.run_discovery(
                    pathway_df_path=str(d),
                    probe_gene_map_path=probe,
                    beta_matrix_path=beta,
                    results_dir=rd,
                    gene_reference_path=gene_reference,
                    entrez_email=snap.get("entrez_email") or None,
                    entrez_api_key=snap.get("entrez_api_key") or None,
                    ranking_mode=rm,
                    output_basename="discovery_pathways",
                ),
            )
            any_ran = True
            if self._steps["discovery"].status != "ok":
                any_failed = True

        if not any_ran:
            self._set_step_status(
                "discovery",
                "skip",
                "no discovery inputs found in either branch",
            )
        elif not any_failed:
            self._set_step_status("discovery", "ok", "z-scores + all-pathways")

    def _run_step(self, key: str, fn: Callable[[], pipeline.StepResult]) -> None:
        self._set_step_status(key, "running", "")
        started = time.time()

        # Capture prints into raw log
        import contextlib
        import sys

        writer = _QueueWriter(self._events)
        with contextlib.redirect_stdout(writer), contextlib.redirect_stderr(writer):
            result = fn()

        elapsed = time.time() - started
        if result.ok:
            detail = ", ".join(
                f"{k}={v}" for k, v in result.metrics.items()
            )
            self._set_step_status(key, "ok", f"{detail}  ({elapsed:.1f}s)".strip())
            if key == "discovery" and result.metrics:
                attached = result.metrics.get("genes_attached", 0)
                with_genes = result.metrics.get("pathways_with_genes", 0)
                total = result.metrics.get("pathways_total", 0)
                ranked = result.metrics.get("ranked_pathways", 0)
                ref = result.metrics.get("gene_reference", "")
                lines = [
                    "[discovery] ",
                    f"{with_genes}/{total} pathways have gene lists",
                ]
                if attached:
                    lines.append(f" ({attached} attached from reference)")
                lines.append(f"; ranked={ranked}")
                if ref:
                    lines.append(f"; ref={ref}")
                lines.append("\n")
                self._events.put(("structured", "".join(lines)))
                if ranked == 0 and with_genes == 0:
                    self._events.put(
                        (
                            "structured",
                            "[warn] Discovery produced no ranked pathways. "
                            "Set Gene reference TSV and re-run, or use Auto-build…\n",
                        )
                    )
        else:
            self._set_step_status(key, "fail", f"failed  ({elapsed:.1f}s)")

    # ──────────────────────────────────────────────────────────────────────
    # Status rendering
    # ──────────────────────────────────────────────────────────────────────
    def _set_steps_pending(self) -> None:
        for k in self._steps:
            self._set_step_status(k, "pending", "")

    def _mark_cancelled_remaining(self, from_step: str) -> None:
        order = ["step1", "step2", "discovery"]
        start_idx = order.index(from_step)
        for k in order[start_idx:]:
            if self._steps[k].status in ("pending", "running"):
                self._set_step_status(k, "cancel", "cancelled")

    def _mark_discovery_skipped_if_pending(self) -> None:
        if self._steps["discovery"].status == "pending":
            self._set_step_status(
                "discovery",
                "skip",
                "skipped (earlier step failed)",
            )

    def _set_step_status(self, key: str, status: str, detail: str) -> None:
        self._steps[key].status = status
        self._steps[key].detail = detail

        icon = {
            "pending": "○",
            "running": "⏳",
            "ok": "✅",
            "fail": "❌",
            "cancel": "⏹",
            "skip": "—",
        }.get(status, "○")
        icon_var, text_var = self._status_vars[key]
        text = self._steps[key].label
        if detail:
            text = f"{text} — {detail}"
        self._events.put(("status", f"{key}|{icon}|{text}"))

    # ──────────────────────────────────────────────────────────────────────
    # Output helpers
    # ──────────────────────────────────────────────────────────────────────
    def _open_output_folder(self) -> None:
        out = self._out_dir.resolve()
        if not out.exists():
            messagebox.showinfo("No output yet", f"{out} does not exist yet.")
            return
        try:
            import subprocess
            subprocess.Popen(["xdg-open", str(out)])
        except Exception as exc:
            messagebox.showerror("Open failed", str(exc))

    def _open_network_dialog(self) -> None:
        """Open the Network Construction dialog as a Toplevel."""
        from . import network_dialog

        try:
            dlg = network_dialog.NetworkDialog(
                self,
                run_dir=self._out_dir,
                results_dir=self._results_dir,
                events=self._events,
            )
            dlg.transient(self)
            dlg.focus_set()
        except Exception as exc:
            messagebox.showerror("Network dialog failed", str(exc))

    def _open_results_folder(self) -> None:
        out = Path(self._results_dir_var.get().strip() or "results").resolve()
        if not out.exists():
            messagebox.showinfo("No results yet", f"{out} does not exist yet.")
            return
        try:
            import subprocess
            subprocess.Popen(["xdg-open", str(out)])
        except Exception as exc:
            messagebox.showerror("Open failed", str(exc))

    # ──────────────────────────────────────────────────────────────────────
    # Event loop
    # ──────────────────────────────────────────────────────────────────────
    def _append_text(self, widget: tk.Text, s: str) -> None:
        widget.configure(state="normal")
        widget.insert(tk.END, s)
        widget.see(tk.END)
        widget.configure(state="disabled")

    def _drain_events(self) -> None:
        try:
            while True:
                kind, payload = self._events.get_nowait()
                if kind == "raw":
                    self._append_text(self._raw, payload)
                elif kind == "structured":
                    self._append_text(self._structured, payload)
                elif kind == "status":
                    key, icon, text = payload.split("|", 2)
                    icon_var, text_var = self._status_vars[key]
                    icon_var.set(icon)
                    text_var.set(text)
                elif kind == "ui" and payload == "run_finished":
                    self._progress.stop()
                elif kind == "ui" and payload == "build_ref_done":
                    self._build_ref_btn.configure(state="normal")
                elif kind == "ui" and payload.startswith("disc_pathway|"):
                    _, path = payload.split("|", 1)
                    if path.strip():
                        self._disc_pathway_var.set(path.strip())
                        self._discovery_pathway_df = Path(path.strip())
                elif kind == "ui" and payload.startswith("disc_gene_ref|"):
                    _, path = payload.split("|", 1)
                    if path.strip():
                        self._disc_gene_ref_var.set(path.strip())
                        self._discovery_gene_ref = Path(path.strip())
                else:
                    # ignore unknown
                    pass
        except queue.Empty:
            pass
        finally:
            self.after(80, self._drain_events)


class _TkQueueLogHandler(logging.Handler):
    def __init__(self, q: queue.Queue[tuple[str, str]]):
        super().__init__()
        self._q = q

    def emit(self, record: logging.LogRecord) -> None:
        try:
            msg = self.format(record)
        except Exception:
            msg = record.getMessage()
        self._q.put(("structured", msg + "\n"))


def main() -> None:
    app = GuiApp()
    app.mainloop()


if __name__ == "__main__":
    main()

