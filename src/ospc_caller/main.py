# ospc_caller.py
# 2025-MAY-23
# Michael J. Foster
# github.com/mjfos2r

from . import __about__ as about

__version__ = about.__version__

import argparse
import glob
import importlib
import os
from collections import defaultdict
from pathlib import Path

import pandas
from Bio import SeqIO
from Bio.Blast import NCBIXML
from intervaltree import IntervalTree

from .blast_tools import BlastManager

# init blast_manager
blast_manager = BlastManager()
os.environ["PATH"] = f"{blast_manager.blast_path}:os.environ['PATH']"


def _existing_file(path_str: str) -> Path:
    p = Path(path_str)
    if not p.is_file():
        raise argparse.ArgumentTypeError(f"Input FASTA not found: {p}")
    return p


def _db_path(path_str: str = None) -> Path:
    """
    Find the database directory within the package installation.
    *OR*
    convert the passed path and return it.

    Returns:
        Path: Path to the database directory.
    """
    if path_str != "def_db":
        return Path(path_str)

    try:
        # print("Looking for bundled databases: [ 'wp', 'pf32' ]")
        spec = importlib.util.find_spec(__package__)

        if spec and spec.origin:
            package_dir = Path(spec.origin).parent
            db_path = package_dir / "db"
            # print(f"Looking in: {package_dir}")

            if db_path.exists():
                # print(f"Found DB directory: {db_path}")
                db_path_contents = os.listdir(db_path)
                # print(f"Contents: {db_path_contents}")
                return db_path

    except (ImportError, AttributeError):
        pass

    # if package detection failed, check if running from src
    print(
        "Could not detect package location. We're going to look relative to the location of this file."
    )
    current_dir = Path(__file__).parent.absolute()
    print(f"Current directory: {current_dir}")
    # is db in the current source directory structure?
    repo_db_path = current_dir.parent / "db"
    if repo_db_path.exists():
        repo_db_contents = os.listdir(repo_db_path)
        print("Found db directory relative to this file!")
        print(f"Path: {repo_db_path}")
        print(f"Contents: {repo_db_contents}")
        return repo_db_path
    print(
        "Could not find db relative to package location or relative to this file. Defaulting to the container path: '/db'"
    )
    return Path("/db")  # if all else fails return the container path. (BAD)


# this is when dbs exist and are of proper version.
def get_db_type(db_dir):
    """Get the database name and type for execution"""
    db_dir = db_dir.resolve() if isinstance(db_dir, Path) else Path(db_dir).resolve()
    print(f"DB_Dir: {db_dir}")
    db_dir_contents = os.listdir(db_dir)
    print(db_dir_contents)
    try:
        print(f"Getting database information from databases contained in: {db_dir}")
        print(f"Contents: {db_dir_contents}")
        result = blast_manager.run_blast_command(
            "blastdbcmd",
            list=db_dir,
            recursive=True,
        )
    except Exception as exc:
        print(f"[get_db_type] blastdbcmd failed: {exc}")
        return []

    db_prog_pairs: list[tuple[str, str]] = []

    for line in (
        result.stdout.splitlines()
    ):  # [:-1]:  # last line is empty so don't iterate to it!
        if not line.strip():
            continue

        parts = line.split()
        if len(parts) < 2:
            print(f"[get_db_type] Unrecognized line: {line!r}")
            continue

        name, db_type = parts[0], parts[1].lower()

        if db_type == "protein":
            program = "blastx"
        elif db_type == "nucleotide":
            program = "blastn"
        else:
            print(f"[get_db_type] Unknown DB type {db_type!r} for {name}")
            continue
        db_prog_pairs.append((name, program))
        print(f"[get_db_type] {name:<40} -> {program}")
    return db_prog_pairs


def get_blast_command(prog, input_file, output_path, database, threads):
    """Construct a params dict from the given input for use in run_blast()"""
    file_id = Path(input_file).stem
    output_file = f"{output_path}/{file_id}_blast_results.xml"
    return {
        "program": prog,
        "query": input_file,
        "db": database,
        "out": output_file,
        "evalue": "1e-100",
        "num_threads": threads,
        "outfmt": "5",
        "max_target_seqs": "5",
        "max_hsps": "10",
    }


def run_blast(params):
    """Run a blast command using blast_manager"""
    try:
        if isinstance(params, dict):
            program = params.pop(
                "program", "blastn"
            )  # blastn if we don't have one.. FIX
            return blast_manager.run_blast_command(program, **params)
        return (
            f"SUCCESS: {' '.join(command)}" if result.returncode == 0 else result.stderr
        )
    except subprocess.CalledProcessError as e:
        return f"FAILURE: '{command}'\nerror: {e.stderr}"
    except Exception as e:
        return f"An unexpected error occurred: {str(e)}"


def calculate_percent_identity_and_coverage(alignment):
    total_identities = 0
    total_alignment_length = 0
    query_intervals = IntervalTree()
    subject_intervals = IntervalTree()

    for hsp in alignment.hsps:
        total_identities += hsp.identities
        total_alignment_length += hsp.align_length

        # Add HSP interval to the query and subject intervals
        query_start, query_end = sorted([hsp.query_start, hsp.query_end])
        subject_start, subject_end = sorted([hsp.sbjct_start, hsp.sbjct_end])

        query_intervals.addi(query_start, query_end)
        subject_intervals.addi(subject_start, subject_end)

    # Merge overlapping intervals to calculate the covered length
    ref_covered_length = sum(interval.length() for interval in subject_intervals)
    contig_covered_length = sum(interval.length() for interval in query_intervals)

    # Calculate overall percent identity
    overall_percent_identity = (
        (total_identities / total_alignment_length) * 100
        if total_alignment_length != 0
        else 0
    )

    return {
        "overall_percent_identity": overall_percent_identity,
        "query_covered_length": contig_covered_length,
        "ref_covered_length": ref_covered_length,
        "covered_intervals": [
            (interval.begin, interval.end) for interval in subject_intervals
        ],
        "query_intervals": [
            (interval.begin, interval.end) for interval in query_intervals
        ],
        "subject_hit_coords": [
            (hsp.sbjct_start, hsp.sbjct_end) for hsp in alignment.hsps
        ],
    }


def get_contig_len(input_file, contig_id):
    """Get contig length directly from the input FASTA file"""
    fasta_file = input_file
    for record in SeqIO.parse(fasta_file, "fasta"):
        if record.id.split()[0] == contig_id.split()[0]:
            return len(record.seq)
        else:
            continue


def parse_hit_id(hit_id):
    """this is how strain and plasmid name are parsed from the ospc hit ID"""
    gene_id_list = hit_id.strip().split("-")
    ospC_type = gene_id_list[-1]
    ref_id = gene_id_list[0].replace(">", "").replace("_OspC", "")

    return ref_id, ospC_type


def parse_blast_xml(xml_file, args, *, dbs_dir: Path) -> dict:
    """
    rewritten XML parsing function.
    """
    # ---------------- prep ----------------
    assembly_id = Path(xml_file).stem.replace("_blast_results", "")
    dbs_dir = Path(dbs_dir)

    # master field list ( += contig_len which was missing in the old list)
    KEYS = [
        "assembly_id",
        "contig_id",
        "ref_id",
        "ospC_type",
        "query_length",
        "ref_length",
        "overall_percent_identity",
        "query_coverage_percentage",
        "query_covered_length",
        "ref_covered_length",
        "covered_intervals",
        "query_intervals",
        "subject_hit_coords",
    ]
    [
        "assembly_id",
        "contig_id",
        "contig_len",
        "plasmid_id",
        "plasmid_name",
        "strain",
        "query_length",
        "ref_length",
        "overall_percent_identity",
        "query_coverage_percent",  # renamed to match later code
        "query_covered_length",
        "ref_covered_length",
        "covered_intervals",
        "query_intervals",
        "subject_hit_coords",
    ]
    NA = pandas.NA  # convenient alias

    # set up dict for intervals
    blast_hits = defaultdict(list)  # was defaultdict(dict)

    with open(xml_file, "r") as handle:
        for record in NCBIXML.parse(handle):
            contig_id = record.query
            contig_length = record.query_length
            contig_len = get_contig_len(args.input, contig_id)  # ???

            if contig_id not in blast_hits:
                blast_hits[contig_id] = []

            hits = blast_hits[contig_id]

            if len(record.alignments) == 0:
                hits = dict(zip(keys, "NaN" * len(keys)))

            if not record.alignments:
                blast_hits[contig_id].append(
                    {k: NA for k in KEYS}
                    | {
                        "assembly_id": assembly_id,
                        "contig_id": contig_id,
                        "contig_len": contig_len,
                        "query_length": contig_length,
                    }
                )
                continue

            for alignment in record.alignments:
                hit_id = alignment.hit_id
                ref_length = alignment.length

                ref_id, ospC_type = parse_hit_id(hit_id)

                results = {
                    "assembly_id": assembly_id,
                    "contig_id": contig_id,
                    "ref_id": ref_id,
                    "ospC_type": ospC_type,
                    "query_length": contig_length,
                    "ref_length": ref_length,
                }
                alignment_results = calculate_percent_identity_and_coverage(alignment)
                alignment_results["query_coverage_percent"] = (
                    alignment_results["query_covered_length"] / contig_length * 100
                )
                results.update(alignment_results)
                hits.append(results)

    return blast_hits


def get_multiple_contig_hits(hits_df, assembly_id):
    """
    For assemblies with hits on multiple contigs, return the best hit for each contig.
    """
    assembly_hits = hits_df[hits_df["assembly_id"] == assembly_id]
    # Get best hit for each contig based on percent identity
    best_hits = assembly_hits.loc[
        assembly_hits.groupby("contig_id")["overall_percent_identity"].idxmax()
    ]
    return best_hits


def get_hits_table(hits):
    rows = []
    for contig, hits in hits.items():
        for hit in hits:
            rows.append(hit)
    df = pandas.DataFrame(rows)
    return df


def parse_to_tsv(xml_file, full_table_path, args, dbs_dir):
    hits = parse_blast_xml(xml_file, args, dbs_dir)
    hits_df = get_hits_table(hits)
    hits_df.to_csv(full_table_path, sep="\t", index=False)

    if hits_df.empty:
        return pandas.DataFrame(), pandas.DataFrame(), "NA"

    unique_contigs = hits_df["contig_id"].unique()

    if len(unique_contigs) == 1:
        # Single contig - get best hit
        best_hit = hits_df.loc[hits_df["overall_percent_identity"].idxmax()]
        ospc_type = hits_df["ospC_type"]
        return pandas.DataFrame([best_hit]), pandas.DataFrame(), ospc_type
    else:
        # Multiple contigs - get best hit for each contig
        contaminated_hits = hits_df.loc[
            hits_df.groupby("contig_id")["overall_percent_identity"].idxmax()
        ]
        ospc_type = "MULTI"
        return pandas.DataFrame(), contaminated_hits, ospc_type


def parse_results(
    xml_file,
    full_table_path,
    best_table_path,
    contam_table_path,
    tables_dir,
    args,
    db_path,
):
    clean_hits, contam_hits, ospc_type = parse_to_tsv(
        xml_file, full_table_path, args, db_path, best_table_path, tables_dir
    )

    with open(best_table_path.parent / "ospC_type.txt", "w") as handle:
        handle.write(ospc_type)

    # Write clean hits
    if clean_hits:
        clean_hits.to_csv(best_table_path, sep="\t", index=False)
    else:
        pandas.DataFrame().to_csv(best_table_path, sep="\t", index=False)

    # Write contaminated hits
    if contam_hits:
        contaminated_hits = pandas.concat(contam_hits, ignore_index=True)
        contaminated_hits.to_csv(contam_table_path, sep="\t", index=False)
    else:
        pandas.DataFrame().to_csv(contam_table_path, sep="\t", index=False)


def get_results(results_dir, quiet=False):
    return glob.glob(f"{results_dir}/**/*.xml", recursive=True)


class FullVersion(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        print(f"{parser.prog} {__version__}")
        print(blast_manager.versions)
        parser.exit(0)


def main():
    parser = argparse.ArgumentParser(
        prog="ospC_classifier", description="Michael's handy dandy ospC type classifier"
    )
    # Add the arguments
    parser.add_argument(
        "-v",
        "--version",
        nargs=0,
        action=FullVersion,
        help="Show program and BLAST versions, then exit.",
    )
    parser.add_argument(
        "-i",
        "--input",
        type=_existing_file,
        required=True,
        help="Input FASTA file path",
    )
    parser.add_argument(
        "-o", "--output", type=Path, required=True, help="Output directory"
    )
    parser.add_argument(
        "-t",
        "--threads",
        required=False,
        type=int,
        help="How many cores to use?",
        default=4,
    )
    parser.add_argument(
        "-db",
        "--database",
        required=False,
        type=_db_path,
        help="Path to directory containing blast databases (default: built-in dbs)",
        default="def_db",
    )
    args = parser.parse_args()

    # validate database location
    if not args.database.exists():
        parser.error("Database directory not found!")

        # now lets get our dbs to run against
    file_id = Path(args.input).stem
    dbs_dir = args.database
    dbs = get_db_type(dbs_dir)

    print(f"File_ID: {file_id}")
    print(f"Input file: {args.input}")
    print(f"Output directory: {args.output}")
    print(f"Job threads: {args.threads}")
    print(f"Databases: {args.database}")
    print(f"Databases to run against: {dbs}")

    args.output.mkdir(parents=True, exist_ok=True)

    for db in dbs:
        db_path = db[0]
        prog = db[1]
        db_name = Path(db_path).stem
        # define paths
        results_dir = args.output / db_name / "xml_files"
        tables_dir = args.output / db_name / "tables"
        xml_file = results_dir / f"{file_id}_blast_results.xml"
        full_table = tables_dir / f"{file_id}_all.tsv"
        best_table = tables_dir / f"{file_id}_best.tsv"
        contam_table = tables_dir / f"{file_id}_contam.tsv"

        print("Creating results and tables directories.")
        results_dir.mkdir(parents=True, exist_ok=True)
        tables_dir.mkdir(parents=True, exist_ok=True)

        # get params and run blast
        blast_params = get_blast_command(
            prog, args.input, results_dir, db_path, args.threads
        )
        run_blast(blast_params)

        # get results
        results = get_results(results_dir)

        parse_results(args.cpus, results, db_name, tables_dir)

    print("Finished!")
    return 0


if __name__ == "__main__":
    main()
