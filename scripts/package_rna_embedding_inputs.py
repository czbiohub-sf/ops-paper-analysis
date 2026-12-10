"""Bundle the saved RNA embeddings and EBI annotations for extraction into data/."""

import argparse
import hashlib
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo

from score_rna_embeddings import COMPLEX_FILE, VARIANTS


PREFIX = "figures/SI/RNA_embeddings_comparison/"


def input_files(embeddings, complexes, reference_tables):
    yield COMPLEX_FILE, complexes
    for variants in VARIANTS.values():
        for variant in variants:
            name = f"{variant}.npz"
            yield f"embeddings/{name}", embeddings / name
            if reference_tables is not None:
                for table in sorted(reference_tables.glob(f"{variant}__*.csv")):
                    yield f"reference/{table.name}", table
    if reference_tables is not None:
        yield "reference/displayed_flavours.csv", reference_tables / "displayed_flavours.csv"


def package_inputs(embeddings, complexes, output, reference_tables=None):
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as work:
        staged = Path(work) / "inputs.zip"
        with ZipFile(staged, "w") as archive:
            checksums = []
            for name, path in input_files(embeddings, complexes, reference_tables):
                # Fixed member timestamps make the bundle independent of local file mtimes.
                member = ZipInfo(PREFIX + name)
                member.external_attr = 0o100644 << 16
                member.compress_type = ZIP_STORED if path.suffix == ".npz" else ZIP_DEFLATED
                with path.open("rb") as source, archive.open(member, "w") as destination:
                    checksum = hashlib.file_digest(source, "sha256").hexdigest()
                    source.seek(0)
                    copyfileobj(source, destination)
                checksums.append(f"{checksum}  {name}\n")
            manifest = ZipInfo(PREFIX + "SHA256SUMS")
            manifest.external_attr = 0o100644 << 16
            archive.writestr(manifest, "".join(checksums))
        staged.replace(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--embeddings", type=Path, required=True, help="Directory with the candidate NPZ files")
    parser.add_argument("--complexes", type=Path, required=True, help="EBI YAML with the original gene names")
    parser.add_argument("--reference-tables", type=Path, help="Optional original score tables for verification")
    parser.add_argument("--output", type=Path, required=True, help="Destination ZIP file")
    args = parser.parse_args()
    package_inputs(args.embeddings, args.complexes, args.output, args.reference_tables)
    print(args.output)
