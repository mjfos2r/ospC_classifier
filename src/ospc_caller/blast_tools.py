from __future__ import annotations

import os
import subprocess
from importlib import resources
from pathlib import Path


class BlastManager:
    """Manages BLAST binary access and execution"""

    def __init__(self) -> None:
        self.module_dir = Path(__package__).parent
        # locate manage_blast.sh as part of the package.
        top_pkg = Path(__package__).parent.name.split(".", 1)[0]
        scripts_pkg = f"{top_pkg}.scripts"
        with resources.as_file(
            resources.files(scripts_pkg).joinpath("manage_blast.sh")
        ) as script_path:
            self.manage_script = script_path.resolve()

        self.vendor_dir = self.manage_script.parent.parent / "vendor" / "blast"
        self.vendor_dir.mkdir(parents=True, exist_ok=True)
        self.binaries: list[str] = [
            "blastn",
            "blastp",
            "blastx",
            "tblastn",
            "tblastx",
            "makeblastdb",
            "blastdbcmd",
        ]
        self._blast_path: Path | None = None
        self._blast_source: str | None = None
        self._versions: str | None = None
        # todo: convert to dict: zip - binaries | versions
        # todo: add logging

    @property
    def blast_path(self) -> Path:
        """Path object to the directory that holds BLAST binaries."""
        if self._blast_path is None:
            self._initialise_blast()
        return self._blast_path

    @property
    def blast_source(self) -> str | None:
        """get the source of the blast (system or local). This needs to use the check from the bash script."""
        if self._blast_source is None:
            _ = self.blast_path
        return self._blast_source

    @property
    def versions(self) -> str:
        """return a string where each line is a binary and its version"""
        if self._versions is None:
            _ = self._get_versions()
        return self._versions

    def _initialise_blast(self) -> None:
        """Run the shell helper and record its answer."""
        # capture via pipe and merge stderr to stdout for live display.
        proc = subprocess.Popen(
            [str(self.manage_script), "path"],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        last_line = ""
        assert proc.stdout is not None

        for line in proc.stdout:
            print(line, end="")
            last_line = line
        proc.wait()

        if proc.returncode != 0:
            raise RuntimeError(
                f"manage_blast.sh failed with exit-code {proc.returncode}"
            )

        if not last_line.strip():
            raise RuntimeError("manage_blast.sh produced no path on stdout")

        installation_path = Path(last_line.strip())
        if not (installation_path.is_dir() and (installation_path / "blastn").exists()):
            raise RuntimeError(f"Invalid BLAST path reported: {installation_path}")

        self._blast_path = installation_path

        # Source info if available
        src_file = self.vendor_dir / "BLAST_SOURCE"
        if src_file.is_file():
            self._blast_source = src_file.read_text().strip()

    def get_binary_path(self, binary_name) -> Path:
        """get full path to a specified BLAST binary"""
        return self.blast_path / binary_name

    def run_blast_command(self, binary, *args, **kwargs):
        """run any blast command using the managed binaries."""
        print(f"Executing blast command using: {binary}")
        binary_path = self.get_binary_path(binary)
        if not binary_path.exists():
            raise FileNotFoundError(binary_path)

        cmd = [str(binary_path), *map(str, args)]
        if kwargs:
            for key, value in kwargs.items():
                if key.startswith("_"):
                    continue
                if isinstance(value, bool):
                    if value:
                        cmd.append(f"-{key}")
                else:
                    cmd.extend([f"-{key}", str(value)])
        try:
            print(f"Executing command: '{' '.join(cmd)}'")
            return subprocess.run(cmd, check=True, text=True, capture_output=True)
        except subprocess.CalledProcessError as e:
            raise RuntimeError(
                f"BLAST command failed ({' '.join(cmd)})\n"
                f"stdout:\n{e.stdout}\nstderr:\n{e.stderr}"
            ) from e

    def _get_versions(self) -> None:
        """set self.version to a string where each line is composed of the blast binary path and its version"""
        lines = []
        for binary in self.binaries:
            path = self.get_binary_path(binary)
            proc = subprocess.run(
                [str(path), "-version"], check=True, text=True, capture_output=True
            )
            lines.append(f"{binary}\t{proc.stdout.splitlines()[0].split(': ')[1]}")
        self._versions = "\n".join(lines)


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
