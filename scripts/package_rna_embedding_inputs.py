"""Bundle either raw RNA counts or saved embeddings with the EBI annotations."""

import argparse
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo

from score_rna_embeddings import COMPLEX_FILE, VARIANTS


PREFIX = "figures/SI/RNA_embeddings_comparison/"


def input_files(embeddings, complexes, reference_tables, counts):
    yield COMPLEX_FILE, complexes
    if counts is not None:
        yield "raw_counts.h5ad", counts
        return
    for variants in VARIANTS.values():
        for variant in variants:
            name = f"{variant}.npz"
            yield f"embeddings/{name}", embeddings / name
            if reference_tables is not None:
                for table in sorted(reference_tables.glob(f"{variant}__*.csv")):
                    yield f"reference/{table.name}", table
    if reference_tables is not None:
        yield "reference/displayed_flavours.csv", reference_tables / "displayed_flavours.csv"


def package_inputs(embeddings, complexes, output, reference_tables=None, *, counts=None):
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as work:
        staged = Path(work) / "inputs.zip"
        with ZipFile(staged, "w") as archive:
            checksums = []
            for name, path in input_files(embeddings, complexes, reference_tables, counts):
                # Fixed member timestamps make the bundle independent of local file mtimes.
                member = ZipInfo(PREFIX + name)
                member.external_attr = 0o100644 << 16
                member.compress_type = ZIP_STORED if path.suffix == ".npz" else ZIP_DEFLATED
                member.file_size = path.stat().st_size  # lets zipfile select ZIP64 for the H5AD
                with path.open("rb") as source, archive.open(member, "w") as destination:
                    checksum = hashlib.sha256()
                    while chunk := source.read(8 * 1024 * 1024):
                        checksum.update(chunk)
                        destination.write(chunk)
                checksums.append(f"{checksum.hexdigest()}  {name}\n")
            manifest = ZipInfo(PREFIX + ("SHA256SUMS.raw" if counts is not None else "SHA256SUMS"))
            manifest.external_attr = 0o100644 << 16
            archive.writestr(manifest, "".join(checksums))
        staged.replace(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--embeddings", type=Path, help="Directory with the candidate NPZ files")
    inputs.add_argument("--counts", type=Path, help="Raw cell-by-gene count H5AD")
    parser.add_argument("--complexes", type=Path, required=True, help="EBI YAML with the original gene names")
    parser.add_argument("--reference-tables", type=Path, help="Optional original score tables for verification")
    parser.add_argument("--output", type=Path, required=True, help="Destination ZIP file")
    args = parser.parse_args()
    if args.counts is not None and args.reference_tables:
        parser.error("--reference-tables belongs to the saved-embeddings bundle")
    package_inputs(args.embeddings, args.complexes, args.output, args.reference_tables, counts=args.counts)
    print(args.output)
