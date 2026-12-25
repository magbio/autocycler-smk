# Settings, paths and input functions shared by the rules.
import math
import sys
from importlib.machinery import SourceFileLoader
from importlib.util import module_from_spec, spec_from_loader
from pathlib import Path

from snakemake.settings.types import DeploymentMethod
from snakemake.utils import validate

validate(config, "../schemas/config.schema.yaml", set_default=False)


def import_script(name):
    """Import a module from workflow/scripts.

    Snakemake stores files of a workflow deployed from GitHub under names that a plain import
    cannot find, so the module is loaded from its exact path.
    """
    path = str(workflow.source_path(f"../scripts/{name}.py"))
    loader = SourceFileLoader(name, path)
    imported = module_from_spec(spec_from_loader(name, loader))
    sys.modules[name] = imported
    loader.exec_module(imported)


import_script("assembly_selection")
import_script("sample_sheet")
from assembly_selection import select_tool
from sample_sheet import load_input_samples, parse_genome_size

# Allow network filesystem timestamps to settle on both sides of each job.
filesystem_delay = float(config.get("filesystem_delay", 1))
if not math.isfinite(filesystem_delay) or filesystem_delay < 0:
    raise ValueError("filesystem_delay must be a nonnegative finite number")
if filesystem_delay:
    shell.prefix(f"set -euo pipefail; sleep {filesystem_delay}; ")
    shell.suffix(
        "\nautocycler_job_status=$?\n"
        'if (( autocycler_job_status != 0 )); then exit "$autocycler_job_status"; fi\n'
        f"sleep {filesystem_delay}"
    )

# Relative paths start from the directory in which Snakemake runs.
working_dir = Path(config.get("working_dir", "results")).expanduser()
temp_dir = working_dir / Path(config.get("temp_dir", "temp")).expanduser()
results_per_sample_dir = working_dir / "2_results_per_sample"
assembly_dir_all = working_dir / "3_results_all_samples" / "0_final_assembly"
completion_file = temp_dir / "{sample}" / ".completed_run"
run_id = config.get("run_id")

input_files = config.get("samples") or config["input"]
_, samples = load_input_samples(
    [input_files] if isinstance(input_files, str) else input_files,
    config.get("sample_name"),
)


def pixi_environment(name):
    """Return the command prefix that runs a tool in its own Pixi environment.

    The prefix is empty when Conda deploys the software, or without a Pixi workspace.
    """
    manifest = Path(workflow.basedir).resolve().parent / "pixi.toml"
    deployment = workflow.deployment_settings.deployment_method
    if DeploymentMethod.CONDA in deployment or not manifest.is_file():
        return []
    return ["pixi", "run", "--manifest-path", str(manifest), "--locked", "-e", name]


def sample_work_dir(wildcards):
    return str(temp_dir / wildcards.sample)


def get_nanopore_fastq(wildcards):
    return samples[wildcards.sample].reads


def get_raw_reads(wildcards):
    """Return the FASTQ of a sample, or the pooled reads when it has several."""
    reads = get_nanopore_fastq(wildcards)
    if len(reads) == 1:
        return reads
    return rules.pool_reads.output.reads.format(sample=wildcards.sample)


def get_downsampled_reads(wildcards):
    if downsampling_tool == "off":
        return get_raw_reads(wildcards)
    return rules.run_rasusa.output.reads.format(sample=wildcards.sample)


def get_autocycler_reads(wildcards):
    return rules.run_filtlong.output.filtered.format(sample=wildcards.sample)


def read_cap_bp(wildcards):
    """Number of bases to keep when downsampling."""
    genome_size = (
        samples[wildcards.sample].genome_size
        or parse_genome_size(
            config.get("autocycler", {}).get("genome_size", {}).get("bp")
        )
        or parse_genome_size(read_qc.get("assumed_genome_size", 5000000))
    )
    return round(max_read_depth * genome_size)
