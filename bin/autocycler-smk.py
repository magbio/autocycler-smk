import argparse
import csv
import errno
import getpass
import io
import math
import os
import platform
import pty
import re
import shlex
import shutil
import subprocess
import sys
import tomllib
from datetime import datetime
from pathlib import Path
from time import monotonic

import yaml
from snakemake.utils import update_config

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT / "workflow" / "scripts"))

from assembly_selection import SUPPORTED_ASSEMBLERS, get_selected_assemblers, get_subsample_count, select_tool
from report_results import list_main_software, save_versions, summarize_assemblies
from sample_sheet import load_input_samples, parse_genome_size, write_sample_sheet


TERMINAL_ESCAPE = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")


class PtyReader(io.FileIO):
    def readinto(self, buffer):
        try:
            return super().readinto(buffer)
        except OSError as error:
            # Linux reports EIO when the last writer on the slave closes.
            if error.errno == errno.EIO:
                return 0
            raise


def emit(message, log):
    print(message, flush=True)
    print(TERMINAL_ESCAPE.sub("", message), file=log, flush=True)


def execute_in_terminal(command, log, master_fd, slave_fd):
    with io.TextIOWrapper(io.BufferedReader(PtyReader(master_fd, "rb")), errors="replace") as output:
        try:
            process = subprocess.Popen(command, stdout=slave_fd, stderr=subprocess.STDOUT)
        finally:
            os.close(slave_fd)
        with process:
            for line in output:
                emit(line.rstrip("\n"), log)
            return process.wait()


def execute(command, log):
    print(shlex.join(command), file=log, flush=True)
    try:
        if sys.stdout.isatty() and os.environ.get("TERM") != "dumb" and not os.environ.get("NO_COLOR"):
            try:
                master_fd, slave_fd = pty.openpty()
            except OSError:
                pass  # The pipe path also works if a pseudo-terminal is unavailable.
            else:
                return execute_in_terminal(command, log, master_fd, slave_fd)
        with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, errors="replace", bufsize=1) as process:
            for line in process.stdout:
                emit(line.rstrip("\n"), log)
            return process.wait()
    except OSError as error:
        emit(str(error), log)
        return 1


def nonempty(path):
    try:
        return path.is_file() and path.stat().st_size > 0
    except OSError:
        return False


def completed_in_run(path, run_id):
    try:
        return path.read_text().strip() == run_id
    except OSError:
        return False


def report_samples(samples, successful, outdir, log):
    report = outdir / "sample_status.tsv"
    with report.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "status"])
        for sample in samples:
            writer.writerow([sample, "success" if sample in successful else "failed"])
    failed = [sample for sample in samples if sample not in successful]
    emit(f"\nSuccessful samples ({len(successful)}/{len(samples)}):", log)
    for sample in samples:
        if sample in successful:
            emit(f"  {sample}", log)
    emit(f"Failed or incomplete samples ({len(failed)}/{len(samples)}):", log)
    for sample in failed:
        emit(f"  {sample}", log)
    emit(f"Sample status table: {report}", log)
    return not failed


def load_config(path):
    """Load settings. Relative paths start from the file's folder, or from the folder above `config/`."""
    with path.open() as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError(f"Expected a YAML mapping in {path}")
    base = path.parent.parent if path.parent.name == "config" else path.parent
    if "working_dir" in config:
        config["working_dir"] = str((base / Path(config["working_dir"]).expanduser()).resolve())
    if "samples" in config:
        config.setdefault("input", config["samples"])
        del config["samples"]
    if "input" in config:
        inputs = config["input"] if isinstance(config["input"], list) else [config["input"]]
        config["input"] = [str((base / Path(value).expanduser()).absolute()) for value in inputs]
    return config


def archive_inputs(outdir, sample_sheet, samples, config, run_id):
    archive = outdir / "1_input_samples" / run_id
    archive.mkdir(parents=True, exist_ok=True)
    if sample_sheet is not None:
        shutil.copyfile(sample_sheet, archive / "samples_original.csv")
    resolved_sheet = archive / "samples.csv"
    write_sample_sheet(resolved_sheet, samples)
    config["input"] = str(resolved_sheet)
    config.pop("sample_name", None)
    config_path = archive / "config.yaml"
    with config_path.open("w") as handle:
        yaml.safe_dump(config, handle, sort_keys=False)
    return config_path


def main():
    with (PROJECT / "pixi.toml").open("rb") as handle:
        manifest = tomllib.load(handle)
    workflow_version = manifest["workspace"]["version"]
    parser = argparse.ArgumentParser(
        prog="autocycler-smk",
        add_help=False,
        formatter_class=argparse.RawTextHelpFormatter,
        usage=("%(prog)s -i READS [READS ...] -o DIR [options]\n"
               "       %(prog)s -i SAMPLES.csv -o DIR [options]\n"
               "       %(prog)s --configfile YAML [options]"),
        description=(f"autocycler-smk {workflow_version}\n"
                     "Assemble bacterial genomes from Oxford Nanopore reads using Autocycler."),
        epilog=("Examples with Pixi\n"
                "  One sample from two FASTQs\n"
                "    pixi run --locked autocycler-smk -i part1.fq.gz part2.fq.gz -o results\n"
                "  Multiple samples from a CSV\n"
                "    pixi run --locked autocycler-smk -i samples.csv -o results\n"
                "  One sample with a known genome size\n"
                "    pixi run --locked autocycler-smk -i reads.fq.gz --genome-size 2300000 -o results\n"
                "\nThe full execution log is saved in the output directory."),
    )
    inputs_group = parser.add_argument_group("Input")
    inputs_group.add_argument("-i", "--input", dest="inputs", type=Path, nargs="+", action="extend", metavar="FILE",
                              help="One CSV with a row per sample, or FASTQs for one sample.\n"
                                   "FASTQs are pooled. Accepts .fastq or .fq, optionally .gz.\n"
                                   "The CSV requires sample and nanopore columns.")
    inputs_group.add_argument("--samples", dest="inputs", type=Path, nargs="+", action="extend", help=argparse.SUPPRESS)
    inputs_group.add_argument("--sample-name", metavar="NAME",
                              help="Name for direct FASTQ input (default: first FASTQ basename)")
    inputs_group.add_argument("--genome-size", type=int, metavar="BP",
                              help="Known size in bp for samples without a CSV genome_size value.\n"
                                   "By default, estimate each missing genome size with Raven.")

    outputs_group = parser.add_argument_group("Output")
    outputs_group.add_argument("-o", "--outdir", type=Path, metavar="DIR",
                               help="Results directory (default: working_dir from config/config.yaml)")
    outputs_group.add_argument("--temp-dir", type=Path, metavar="DIR",
                               help="Retained working files (default: <outdir>/temp)")

    qc_group = parser.add_argument_group("Read preparation",
                                        "The steps run in this order. Set further Filtlong options in\n"
                                        "config/config.yaml under read_qc.filtlong.")
    qc_group.add_argument("--downsampling", choices=("on", "off"),
                          type=lambda value: "on" if value == "rasusa" else value,
                          help="Randomly downsample deeply sequenced samples with Rasusa (default: off)")
    qc_group.add_argument("--max-depth", type=float, metavar="X",
                          help="Read depth that Rasusa keeps (default: 300). Also switches Rasusa on.")
    qc_group.add_argument("--filtering", choices=("on", "off"),
                          type=lambda value: "on" if value == "filtlong" else value,
                          help="Filter reads with Filtlong, which favours long reads (default: on)")
    qc_group.add_argument("--target-depth", type=float, metavar="X",
                          help="Read depth that Filtlong keeps (default: 100)\n"
                               "Use 0 to keep all reads that pass the length and quality limits.")
    qc_group.add_argument("--trimming", choices=("on", "off"),
                          type=lambda value: "on" if value == "porechop_abi" else value,
                          help="Trim adapters with Porechop_ABI (default: on)")
    qc_group.add_argument("--trim-threads", type=int, help=argparse.SUPPRESS)
    qc_group.add_argument("--trim-args", help=argparse.SUPPRESS)
    qc_group.add_argument("--filter-min-mean-q", type=float, help=argparse.SUPPRESS)
    qc_group.add_argument("--filter-min-length", type=int, help=argparse.SUPPRESS)
    qc_group.add_argument("--filter-keep-percent", type=float, help=argparse.SUPPRESS)
    qc_group.add_argument("--filter-length-weight", type=float, help=argparse.SUPPRESS)
    qc_group.add_argument("--filter-threads", type=int, help=argparse.SUPPRESS)

    assembly_group = parser.add_argument_group("Assembly and subsampling")
    assembly_group.add_argument("-a", "--assemblers", nargs="+", action="extend", choices=SUPPORTED_ASSEMBLERS,
                                metavar="TOOL", help="Select assemblers (default: all six)\n"
                                + ", ".join(SUPPORTED_ASSEMBLERS))
    assembly_group.add_argument("-s", "--subsamples", type=int, metavar="N",
                                help="Number of read subsets per assembler (default: 2, minimum: 2)")

    polishing_group = parser.add_argument_group("Consensus polishing")
    polishing_group.add_argument("--medaka_polishing", choices=("on", "off"),
                                 help="Polish the Autocycler consensus with Medaka (default: on)")
    polishing_group.add_argument("--medaka-polishing", choices=("on", "off"), help=argparse.SUPPRESS)
    polishing_group.add_argument("--polishing", dest="medaka_polishing", choices=("on", "off"),
                                 type=lambda value: "on" if value == "medaka" else value, help=argparse.SUPPRESS)
    polishing_group.add_argument("--medaka-model", help=argparse.SUPPRESS)
    polishing_group.add_argument("--medaka-threads", type=int, help=argparse.SUPPRESS)
    polishing_group.add_argument("--medaka-args", help=argparse.SUPPRESS)

    dcs_group = parser.add_argument_group("Control strand removal")
    dcs_group.add_argument("--dcs-removal", choices=("on", "off"),
                           type=lambda value: "on" if value == "minimap2" else value,
                           help="Remove contigs of the ONT control strand DCS (phage lambda) (default: on)")

    filter_group = parser.add_argument_group("Contig filter")
    filter_group.add_argument("--min-contig-length", type=int, metavar="BP",
                              help="Remove shorter contigs from the final assembly (default: 1000)\n"
                                   "Use 0 to keep all contigs.")
    filter_group.add_argument("--min-contig-coverage", type=float, metavar="X",
                              help="Remove contigs with a lower mean read coverage (default: 10)\n"
                                   "Use 0 to keep all contigs.")

    quality_group = parser.add_argument_group("Quality check")
    quality_group.add_argument("--min-chromosome-percent", type=float, metavar="PCT",
                               help="Minimum length of the longest contig, in %% of the genome size (default: 80)\n"
                                    "Shorter drafts are left out, and shorter final assemblies are marked\n"
                                    "INCOMPLETE. Use 0 to switch this off.")

    execution_group = parser.add_argument_group("Execution settings")
    execution_group.add_argument("-c", "--cores", type=int, metavar="N", help="Total CPU cores (default: 16)")
    execution_group.add_argument("--dry-run", action=argparse.BooleanOptionalAction, default=None,
                                 help="Preview the scheduled jobs")
    execution_group.add_argument("--configfile", type=Path, metavar="YAML",
                                 help="Override workflow and assembler settings using a configuration file")

    information_group = parser.add_argument_group("Information")
    information_group.add_argument("-h", "--help", action="help", help="Show this help message and exit")
    information_group.add_argument("--version", action="version", version=f"%(prog)s {workflow_version}",
                                   help="Show the workflow version and exit")
    if len(sys.argv) == 1:
        parser.print_help()
        return 0
    args = parser.parse_args()

    try:
        config = load_config(PROJECT / "config" / "config.yaml")
        if args.configfile:
            update_config(config, load_config(args.configfile.expanduser().resolve()))
        execution = config["execution"]
        execution.pop("save_log", None)
        for option in ("cores", "dry_run"):
            if getattr(args, option) is not None:
                execution[option] = getattr(args, option)
            setattr(args, option, execution[option])
        inputs = args.inputs if args.inputs is not None else config["input"]
        sample_name = args.sample_name if args.sample_name is not None else config.get("sample_name")
        outdir = Path(args.outdir or config["working_dir"]).expanduser().resolve()
        temp_dir = (args.temp_dir.expanduser().resolve() if args.temp_dir else
                    (outdir / Path(config["temp_dir"]).expanduser()).resolve())
        latency_wait = execution.get("latency_wait", 60)
        filesystem_delay = float(config.get("filesystem_delay", 1))
        keep_going = execution.get("keep_going", True)
        read_qc = config["read_qc"]
        for option, key in (("downsampling", "downsampling"), ("max_depth", "max_depth"),
                            ("trimming", "trimming"), ("filtering", "filtering"),
                            ("trim_threads", "porechop_threads"), ("trim_args", "porechop_args")):
            if getattr(args, option) is not None:
                read_qc[key] = getattr(args, option)
        if args.max_depth is not None and args.downsampling is None:
            read_qc["downsampling"] = "on"
        read_qc["downsampling"] = select_tool(read_qc.get("downsampling", "off"), "rasusa")
        read_qc["trimming"] = select_tool(read_qc.get("trimming", "porechop_abi"), "porechop_abi")
        read_qc["filtering"] = select_tool(read_qc.get("filtering", "filtlong"), "filtlong")
        filtlong = read_qc["filtlong"]
        filtlong.pop("target_bases", None)
        for key in ("min_mean_q", "min_length", "keep_percent", "length_weight", "threads"):
            value = getattr(args, f"filter_{key}")
            if value is not None:
                filtlong[key] = value
        if args.target_depth is not None:
            filtlong["target_depth"] = args.target_depth
        target_depth = filtlong.setdefault("target_depth", 100)
        if type(target_depth) not in (int, float) or not 0 <= target_depth < math.inf:
            raise ValueError("The read depth to keep (--target-depth or read_qc.filtlong.target_depth) must be "
                             "a number. Use 0 to keep all reads that pass the length and quality limits")
        if filtlong.get("keep_percent") is not None and not 0 < float(filtlong["keep_percent"]) < 100:
            raise ValueError("Filtlong keep_percent must be greater than 0 and less than 100")
        max_depth = read_qc.setdefault("max_depth", 300)
        if type(max_depth) not in (int, float) or not 0 < max_depth < math.inf:
            raise ValueError("The read depth to keep (--max-depth or read_qc.max_depth) must be a positive number. "
                             "To keep all reads, use --downsampling off or read_qc.downsampling: off")
        read_qc.pop("assumed_genome_size", None)
        polishing = config["polishing"]
        if args.medaka_polishing is not None:
            polishing["tool"] = args.medaka_polishing
        polishing["tool"] = select_tool(polishing.get("tool", "medaka"), "medaka")
        for key in ("model", "threads", "args"):
            value = getattr(args, f"medaka_{key}")
            if value is not None:
                polishing["medaka"][key] = value
        dcs_removal = config.setdefault("dcs_removal", {})
        if args.dcs_removal is not None:
            dcs_removal["tool"] = args.dcs_removal
        dcs_removal["tool"] = select_tool(dcs_removal.get("tool", "minimap2"), "minimap2")
        contig_filter = config.setdefault("contig_filter", {})
        if args.min_contig_length is not None:
            contig_filter["min_length"] = args.min_contig_length
        min_contig_length = contig_filter.setdefault("min_length", 1000)
        if type(min_contig_length) is not int or min_contig_length < 0:
            raise ValueError("The minimum contig length (--min-contig-length or contig_filter.min_length) "
                             "must be a whole number in bp. Use 0 to keep all contigs")
        if args.min_contig_coverage is not None:
            contig_filter["min_coverage"] = args.min_contig_coverage
        min_contig_coverage = contig_filter.setdefault("min_coverage", 10)
        if type(min_contig_coverage) not in (int, float) or not 0 <= min_contig_coverage < math.inf:
            raise ValueError("The minimum contig coverage (--min-contig-coverage or contig_filter.min_coverage) "
                             "must be a number. Use 0 to keep all contigs")
        quality_check = config["quality_check"]
        if args.min_chromosome_percent is not None:
            quality_check["min_chromosome_percent"] = args.min_chromosome_percent
        min_chromosome_percent = quality_check["min_chromosome_percent"]
        if type(min_chromosome_percent) not in (int, float) or not 0 <= min_chromosome_percent <= 100:
            raise ValueError("The minimum length of the longest contig (--min-chromosome-percent or "
                             "quality_check.min_chromosome_percent) must be between 0 and 100")
        quality_check["draft_filter"] = select_tool(quality_check["draft_filter"], "on")
        if any(type(threads) is not int or threads < 1 for threads in (
            read_qc.get("porechop_threads", 16), read_qc["filtlong"].get("threads", 4),
            polishing["medaka"].get("threads", 4),
        )):
            raise ValueError("Read QC and Medaka thread counts must be positive integers")
        assembly_settings = config["autocycler"]
        genome_size_settings = assembly_settings.setdefault("genome_size", {})
        if args.genome_size is not None:
            genome_size_settings["bp"] = args.genome_size
        genome_size_settings["bp"] = parse_genome_size(genome_size_settings.get("bp"))
        if args.assemblers is not None:
            assembly_settings["selected_assemblers"] = args.assemblers
        if args.subsamples is not None:
            assembly_settings["subsample"]["count"] = args.subsamples
        selected_assemblers = get_selected_assemblers(assembly_settings)
        subset_count = get_subsample_count(assembly_settings)
        assembly_settings["selected_assemblers"] = list(selected_assemblers)
        assembly_settings["subsample"]["count"] = subset_count
    except (OSError, KeyError, TypeError, ValueError, yaml.YAMLError) as error:
        parser.error(f"Invalid configuration: {error}")
    if type(args.cores) is not int or args.cores < 1:
        parser.error("--cores must be positive")
    if type(latency_wait) is not int or latency_wait < 0:
        parser.error("Configuration execution.latency_wait must be nonnegative")
    if not math.isfinite(filesystem_delay) or filesystem_delay < 0:
        parser.error("Configuration filesystem_delay must be nonnegative and finite")
    if not isinstance(keep_going, bool) or not isinstance(args.dry_run, bool):
        parser.error("Execution keep_going and dry_run settings must be booleans")
    try:
        sample_sheet, samples = load_input_samples(inputs, sample_name)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    results_dir = outdir / "3_results_all_samples"
    targets = {sample: results_dir / "0_final_assembly" / f"{sample}.fasta" for sample in samples}
    completions = {sample: temp_dir / sample / ".completed_run" for sample in samples}
    missing = {}
    for sample, info in samples.items():
        missing_reads = [path for path in info.reads if not Path(path).is_file()]
        if missing_reads:
            missing[sample] = missing_reads
    active = [sample for sample in samples if sample not in missing] if keep_going else list(samples)
    started = datetime.now().astimezone()
    start_clock = monotonic()
    run_id = started.strftime("run-%Y%m%d_%H%M%S_%f")
    config.update(working_dir=str(outdir), temp_dir=str(temp_dir), filesystem_delay=filesystem_delay,
                  run_id=run_id)
    config_path = archive_inputs(outdir, sample_sheet, samples, config, run_id)

    command = [
        "snakemake",
        "--snakefile", str(PROJECT / "workflow" / "Snakefile"),
        "--workflow-profile", str(PROJECT / "profiles" / "default"),
        "--directory", str(outdir),
        "--cores", str(args.cores),
        "--latency-wait", str(latency_wait),
        "--configfile", str(config_path),
    ]
    if keep_going:
        command.append("--keep-going")
        if missing:
            command[1:1] = [str(completions[sample]) for sample in active]
    if args.dry_run:
        command.append("--dry-run")

    log_path = outdir / f"autocycler-smk_{run_id}.log"
    with log_path.open("x", encoding="utf-8") as log:
        emit(f"Run log: {log_path}", log)
        emit(f"Started: {started.isoformat()}", log)
        print(f"User: {getpass.getuser().split('@', 1)[0]}\n"
              f"Host: {platform.node()}\n"
              f"System: {platform.platform()} (Python {platform.python_version()})\n"
              f"Working directory: {Path.cwd()}\n"
              f"Invocation: {shlex.join(['autocycler-smk', *sys.argv[1:]])}", file=log, flush=True)
        emit(f"Samples: {len(samples)}", log)
        emit(f"Assemblers: {', '.join(selected_assemblers)}", log)
        emit(f"Read subsets per assembler: {subset_count}", log)
        emit("Read downsampling: " + ("off" if read_qc["downsampling"] == "off" else
                                      f"rasusa, above {max_depth:g}x"), log)
        emit("Read filtering: " + ("off" if read_qc["filtering"] == "off" else "filtlong, " + (
            f"best reads up to {target_depth:g}x" if target_depth else "no depth limit")), log)
        emit(f"Adapter trimming: {read_qc['trimming']}", log)
        emit("Minimum length of the longest contig: " + (
            f"{min_chromosome_percent:g}% of the genome size" if min_chromosome_percent else "off"), log)
        emit(f"Consensus polishing: {polishing['tool']}", log)
        emit(f"DCS control strand removal: {dcs_removal['tool']}", log)
        emit("Contig length filter: " + (f"{min_contig_length} bp" if min_contig_length else "off"), log)
        emit("Contig coverage filter: " + (f"{min_contig_coverage:g}x" if min_contig_coverage else "off"), log)
        emit(f"autocycler-smk version: {workflow_version}", log)
        if sample_sheet is not None:
            emit(f"Original sample sheet: {sample_sheet}", log)
        else:
            emit(f"Input FASTQ files: {sum(len(info.reads) for info in samples.values())}", log)
        print(f"Archived effective configuration: {config_path}", file=log, flush=True)
        if keep_going:
            for sample, paths in missing.items():
                emit(f"Skipping {sample}: input FASTQ missing: {', '.join(paths)}", log)
        returncode = execute(command, log) if active else 1
        if not args.dry_run:
            successful = {sample for sample in active if sample not in missing
                          and nonempty(targets[sample]) and completed_in_run(completions[sample], run_id)}
            results_dir.mkdir(parents=True, exist_ok=True)
            all_successful = report_samples(samples, successful, outdir, log)
            if not all_successful:
                returncode = returncode or 1
            try:
                summarize_assemblies(outdir, temp_dir, {sample: target for sample, target in targets.items()
                                                       if sample in successful},
                                     [sample for sample in samples if sample not in successful],
                                     args.cores, config, lambda message: emit(message, log), log)
            except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
                if isinstance(error, subprocess.CalledProcessError):
                    emit(f"Could not summarize assemblies: seqkit stats failed with exit code {error.returncode}", log)
                    if error.stderr:
                        emit(error.stderr.rstrip(), log)
                else:
                    emit(f"Could not summarize assemblies: {error}", log)
                returncode = returncode or 1
        elif missing:
            returncode = returncode or 1
        try:
            estimate_genome_size = genome_size_settings["bp"] is None and any(
                samples[sample].genome_size is None for sample in active)
            save_versions(results_dir / "version" / run_id, manifest, lambda message: emit(message, log),
                          list_main_software(config, estimate_genome_size),
                          medaka_selected=polishing['tool'] == 'medaka')
        except (OSError, ValueError, KeyError) as error:
            emit(f"Could not save version report: {error}", log)
            returncode = returncode or 1
        emit(f"Finished: {datetime.now().astimezone().isoformat()} "
             f"(elapsed {monotonic() - start_clock:.1f} s, exit code {returncode})", log)
    return returncode


if __name__ == "__main__":
    sys.exit(main())
