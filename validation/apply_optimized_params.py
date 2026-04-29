"""Apply optimized parameters to pipeline configuration.

Reads optimized_parameters.json and updates the default configuration
in src/pathway_discovery.py
"""

from __future__ import annotations

import json
import re
from pathlib import Path


def read_optimized_params(params_file: Path) -> dict:
    """Read optimized parameters from JSON file."""
    with open(params_file) as f:
        return json.load(f)


def update_pipeline_config(params: dict, config_file: Path) -> None:
    """Update default values in PipelineConfig dataclass.

    Parameters
    ----------
    params : dict
        Optimized parameter values
    config_file : Path
        Path to src/pathway_discovery.py
    """
    # Read the file
    with open(config_file) as f:
        content = f.read()

    # Backup original file
    backup_file = config_file.with_suffix('.py.backup')
    with open(backup_file, 'w') as f:
        f.write(content)
    print(f"Created backup: {backup_file}")

    # Update each parameter in the PipelineConfig dataclass
    param_mapping = {
        'bc_step2_min_score': r'(bc_step2_min_score:\s*float\s*=\s*)[\d.]+',
        'bc_q_gate': r'(bc_q_gate:\s*float\s*=\s*)[\de\-\.]+',
        'bc_k_gate': r'(bc_k_gate:\s*int\s*=\s*)\d+',
        'bc_w_q': r'(bc_w_q:\s*float\s*=\s*)[\d.]+',
        'bc_w_k': r'(bc_w_k:\s*float\s*=\s*)[\d.]+',
        'bc_w_sigcount': r'(bc_w_sigcount:\s*float\s*=\s*)[\d.]+',
        'bc_w_evidence': r'(bc_w_evidence:\s*float\s*=\s*)[\d.]+',
        'bc_w_subtype': r'(bc_w_subtype:\s*float\s*=\s*)[\d.]+',
        'bc_s_q_cap': r'(bc_s_q_cap:\s*float\s*=\s*)[\d.]+',
        'bc_de_set_top_n': r'(bc_de_set_top_n:\s*int\s*=\s*)\d+',
        'bc_max_gene_set_size': r'(bc_max_gene_set_size:\s*int\s*=\s*)\d+',
    }

    updated_params = []
    for param_name, pattern in param_mapping.items():
        if param_name in params:
            value = params[param_name]
            # Format the replacement
            if isinstance(value, float):
                if value < 0.001:
                    # Use scientific notation for very small values
                    replacement = f"\\g<1>{value:.4g}"
                else:
                    replacement = f"\\g<1>{value:.4g}"
            else:
                replacement = f"\\g<1>{value}"

            # Perform replacement
            new_content, n_subs = re.subn(pattern, replacement, content)
            if n_subs > 0:
                content = new_content
                updated_params.append(f"  {param_name}: {value}")
            else:
                print(f"Warning: Could not find pattern for {param_name}")

    # Write updated content
    with open(config_file, 'w') as f:
        f.write(content)

    print(f"\nUpdated {config_file} with optimized parameters:")
    for param in updated_params:
        print(param)


def create_env_file(params: dict, env_file: Path) -> None:
    """Create or update .env file with optimized parameters.

    Parameters
    ----------
    params : dict
        Optimized parameter values
    env_file : Path
        Path to .env file
    """
    env_lines = []

    if env_file.exists():
        with open(env_file) as f:
            env_lines = f.readlines()

    # Parameter name mapping
    env_names = {
        'bc_step2_min_score': 'BC_STEP2_MIN_SCORE',
        'bc_q_gate': 'BC_Q_GATE',
        'bc_k_gate': 'BC_K_GATE',
        'bc_w_q': 'BC_W_Q',
        'bc_w_k': 'BC_W_K',
        'bc_w_sigcount': 'BC_W_SIGCOUNT',
        'bc_w_evidence': 'BC_W_EVIDENCE',
        'bc_w_subtype': 'BC_W_SUBTYPE',
        'bc_s_q_cap': 'BC_S_Q_CAP',
        'bc_de_set_top_n': 'BC_DE_SET_TOP_N',
        'bc_max_gene_set_size': 'BC_MAX_GENE_SET_SIZE',
    }

    # Update or add parameters
    updated = set()
    for i, line in enumerate(env_lines):
        for param_name, env_name in env_names.items():
            if line.startswith(f"{env_name}="):
                if param_name in params:
                    env_lines[i] = f"{env_name}={params[param_name]}\n"
                    updated.add(param_name)
                break

    # Add any parameters that weren't already in the file
    for param_name, env_name in env_names.items():
        if param_name in params and param_name not in updated:
            env_lines.append(f"{env_name}={params[param_name]}\n")

    # Write .env file
    with open(env_file, 'w') as f:
        f.writelines(env_lines)

    print(f"\nUpdated {env_file}")


def main():
    """Main application workflow."""
    import sys

    print("=" * 80)
    print("APPLYING OPTIMIZED PARAMETERS")
    print("=" * 80)

    # Paths
    repo_root = Path(__file__).parent.parent
    params_file = repo_root / "validation/optimization_results/optimized_parameters.json"
    config_file = repo_root / "src/pathway_discovery.py"
    env_file = repo_root / ".env"

    # Check if params file exists
    if not params_file.exists():
        print(f"Error: {params_file} not found!")
        print("Please run validation/optimize_thresholds.py first")
        return

    # Read optimized parameters
    params = read_optimized_params(params_file)
    print("\nOptimized parameters:")
    for param, value in params.items():
        if isinstance(value, float):
            print(f"  {param}: {value:.4g}")
        else:
            print(f"  {param}: {value}")

    # Ask for confirmation (skip with --yes)
    print("\nThis will update:")
    print(f"  1. {config_file} (default values in PipelineConfig)")
    print(f"  2. {env_file} (environment variables)")
    if "--yes" in sys.argv or "-y" in sys.argv:
        print("\n--yes flag set; proceeding without prompt.")
    else:
        response = input("\nProceed? (yes/no): ")
        if response.lower() not in ['yes', 'y']:
            print("Aborted.")
            return

    # Update configuration file
    print("\n" + "=" * 80)
    print("UPDATING CONFIGURATION")
    print("=" * 80)
    update_pipeline_config(params, config_file)

    # Update .env file
    create_env_file(params, env_file)

    print("\n" + "=" * 80)
    print("COMPLETE")
    print("=" * 80)
    print("\nOptimized parameters have been applied!")
    print("\nNext steps:")
    print("  1. Review the changes in src/pathway_discovery.py")
    print("  2. Re-run your analysis:")
    print("     python src/pipeline.py")
    print("  3. Check validation/optimization_results/optimization_report.md")
    print("     for performance metrics")


if __name__ == "__main__":
    main()
