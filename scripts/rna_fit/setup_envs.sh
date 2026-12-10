#!/usr/bin/env bash
# Install the isolated Linux x86-64 environments for optional raw-count fits.
set -euo pipefail

fit_dir=$(cd "$(dirname "$0")" && pwd)
env_root=${RNA_FIT_ENV_ROOT:-"$fit_dir/../../.rna-fit-envs"}
mkdir -p "$env_root"
env_root=$(cd "$env_root" && pwd)
export PYTHONNOUSERSITE=1
unset PYTHONPATH

checkout_model() {
    local url=$1 revision=$2 dest="$env_root/$3"
    if [[ ! -d "$dest" ]]; then
        git clone --quiet --no-checkout "$url" "$dest"
        git -C "$dest" checkout --quiet --detach "$revision"
    fi
    if [[ $(git -C "$dest" rev-parse HEAD) != "$revision" ]]; then
        echo "Expected $revision at $dest. Choose a fresh RNA_FIT_ENV_ROOT." >&2
        return 1
    fi
}

if [[ $# == 0 ]]; then
    set -- cpu contrastivevi contrastivevi_plus svaeplus
fi
for name in "$@"; do
    case "$name" in
        cpu) version=3.12; imports='import scanpy, cnmf, pydeseq2' ;;
        contrastivevi) version=3.12; imports='from scvi.external import ContrastiveVI' ;;
        contrastivevi_plus) version=3.10; imports='from models.contrastive_vi_plus import ContrastiveVIPlusModel' ;;
        svaeplus) version=3.9; imports='from svae import SpikeSlabVAE' ;;
        *) echo "Choose cpu, contrastivevi, contrastivevi_plus, or svaeplus." >&2; exit 2 ;;
    esac

    prefix="$env_root/$name"
    lock="$fit_dir/requirements/$name.txt"
    python="$prefix/bin/python"
    source_path=""
    if [[ "$name" == contrastivevi_plus ]]; then
        checkout_model https://github.com/insitro/contrastive_vi_plus cf6805e0617072e4c515be7b3fe02bb88a320c76 cvi-plus-source
        source_path="$env_root/cvi-plus-source"
    elif [[ "$name" == svaeplus ]]; then
        checkout_model https://github.com/Genentech/sVAE 48685f6ded5432b01e951fef569f1fc535f5fd7b svae-source
        # This checkout reads its distribution version at import time.
        (cd "$env_root/svae-source" && uv run --no-project --isolated --with poetry-core==1.9.1 \
            python -c 'from poetry.core.masonry.api import prepare_metadata_for_build_wheel; prepare_metadata_for_build_wheel(".")')
        source_path="$env_root/svae-source:$env_root/svae-extra"
    fi

    if [[ -L "$prefix" ]]; then
        # A symlink explicitly selects an existing environment. Leave that prefix under its owner's management.
        [[ -x "$python" ]] || { echo "Missing interpreter in $prefix" >&2; exit 1; }
        if [[ "$name" == svaeplus ]]; then
            uv pip install --python "$python" --target "$env_root/svae-extra" --no-deps packaging==24.1
        fi
    else
        [[ -x "$python" ]] || uv venv --python "$version" "$prefix"
        if [[ "$name" == svaeplus ]]; then
            # Lightning 1.7.7 has legacy wheel metadata accepted by pip 23.
            uv pip install --python "$python" pip==23.3.2
            "$python" -m pip --disable-pip-version-check install --no-deps \
                --find-links https://download.pytorch.org/whl/torch_stable.html -r "$lock"
        else
            uv pip install --python "$python" --no-deps -r "$lock"
        fi
    fi
    PYTHONPATH="$source_path" "$python" - "$version" "$lock" "$imports" <<'PY'
from importlib.metadata import version
from pathlib import Path
import sys

assert ".".join(map(str, sys.version_info[:2])) == sys.argv[1], sys.version
for pin in Path(sys.argv[2]).read_text().splitlines():
    package, expected = pin.split("==")
    actual = version(package)
    if actual != expected:
        raise RuntimeError(f"{package} requires {expected}, found {actual}")
exec(sys.argv[3])
PY
    echo "$name ready at $prefix"
done
