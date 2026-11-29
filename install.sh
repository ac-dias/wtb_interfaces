#!/usr/bin/env bash
# install.sh: installs WanTiBEXOS Tools (wtb_interfaces) into a conda environment of its own.
#
#   ./install.sh                      # environment "wtb_interfaces" in the default conda envs folder
#   ./install.sh -p /opt/wtb_env      # environment at a given prefix
#   ./install.sh --help               # all options
#
# What it does:
#   1. creates a conda environment (conda-forge) with every dependency of the converters: numpy, scipy,
#      sisl, tabulate, phonopy, matplotlib, PySCF, GPAW (+ ASE); PAOFLOW (with mpi4py) on request;
#   2. downloads the GPAW PAW setups (with the dzp bases) into the environment;
#   3. copies the converters and the menu into <env>/share/wtb_interfaces and writes one command per
#      converter (aims2wtb, siesta2wtb, ..., wtb-interfaces for the menu, wtb-python for the Python of the
#      environment), so they run from any folder, with or without activating the environment;
#   4. makes pyscf2wtb and gpaw2wtb importable in the environment (pyscf2wtb.export(mf, ...) in your scripts);
#   5. if Environment Modules (or Lmod) is installed, writes a modulefile: `module load wtb_interfaces`.
#
# Running it again on an existing environment only updates the interface files, the commands and the module
# (use --recreate to rebuild the environment).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VERSION="$(sed -n 's/^ *Version: *\([0-9][0-9.]*\).*/\1/p' "$HERE/wtb_interfaces.py" | head -1)"
VERSION="${VERSION:-0.01}"

ENV_NAME="wtb_interfaces"
PREFIX=""
CONDA=""
PYTHON_VERSION="3.12"
WITH_PYSCF=1
WITH_GPAW=1
WITH_GPAW_DATA=1
WITH_PAOFLOW=0
PAOFLOW_SRC=""
LINK_DIR=""
MODULE=auto
MODULE_DIR=""
MODULE_NAME="wtb_interfaces"
RECREATE=0
DRY_RUN=0

usage() {
    cat <<EOF
Usage: ./install.sh [options]

Environment
  -n, --name NAME          name of the conda environment [$ENV_NAME]
  -p, --prefix DIR         create the environment at DIR instead of by name
      --conda CMD          conda, mamba or micromamba executable [mamba if found, else conda]
      --python X.Y         Python version [$PYTHON_VERSION]
      --recreate           remove and recreate the environment if it exists
Components (all interfaces need numpy/scipy; the defaults install everything except PAOFLOW)
      --no-pyscf           skip PySCF (pyscf2wtb.py and crystal2wtb-soc.py will not work)
      --no-gpaw            skip GPAW (gpaw2wtb.py will not work)
      --no-gpaw-data       do not download the GPAW PAW setups (set GPAW_SETUP_PATH yourself)
      --with-paoflow[=SRC] also install PAOFLOW and mpi4py (OpenMPI from conda-forge), for paoflow2wtb.py:
                           from PyPI, or from the PAOFLOW source folder SRC
Commands
      --link-dir DIR       also link the commands into DIR (e.g. ~/.local/bin, if it is in your PATH)
Environment Modules
      --module-dir DIR     folder where the modulefile is written [the first writable folder of MODULEPATH,
                           else <env>/share/modulefiles]
      --module-name NAME   name of the module [$MODULE_NAME]
      --no-module          do not write a modulefile
Other
      --dry-run            print the commands without running them
  -h, --help               this help
EOF
}

die() { echo "install.sh: error: $*" >&2; exit 1; }
say() { echo "==> $*"; }
run() {
    echo "+ $*"
    if [ "$DRY_RUN" -eq 0 ]; then "$@"; fi
}

while [ $# -gt 0 ]; do
    case "$1" in
        -n|--name) ENV_NAME="$2"; shift 2 ;;
        -p|--prefix) PREFIX="$2"; shift 2 ;;
        --conda) CONDA="$2"; shift 2 ;;
        --python) PYTHON_VERSION="$2"; shift 2 ;;
        --recreate) RECREATE=1; shift ;;
        --no-pyscf) WITH_PYSCF=0; shift ;;
        --no-gpaw) WITH_GPAW=0; WITH_GPAW_DATA=0; shift ;;
        --no-gpaw-data) WITH_GPAW_DATA=0; shift ;;
        --with-paoflow) WITH_PAOFLOW=1; shift ;;
        --with-paoflow=*) WITH_PAOFLOW=1; PAOFLOW_SRC="${1#*=}"; shift ;;
        --link-dir) LINK_DIR="$2"; shift 2 ;;
        --module-dir) MODULE_DIR="$2"; shift 2 ;;
        --module-name) MODULE_NAME="$2"; shift 2 ;;
        --no-module) MODULE=no; shift ;;
        --dry-run) DRY_RUN=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) usage >&2; die "unknown option: $1" ;;
    esac
done

[ -f "$HERE/wtb_interfaces.py" ] && [ -d "$HERE/source" ] || die "run install.sh from the wtb_interfaces folder"

# ------------------------------------------------------------------ conda
if [ -z "$CONDA" ]; then
    for c in mamba conda micromamba; do
        if command -v "$c" >/dev/null 2>&1; then CONDA="$(command -v "$c")"; break; fi
    done
    if [ -z "$CONDA" ] && [ -n "${CONDA_EXE:-}" ]; then CONDA="$CONDA_EXE"; fi
    if [ -z "$CONDA" ]; then
        for d in "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3" /opt/conda; do
            if [ -x "$d/bin/conda" ]; then CONDA="$d/bin/conda"; break; fi
        done
    fi
fi
[ -n "$CONDA" ] && command -v "$CONDA" >/dev/null 2>&1 || \
    die "conda not found: install Miniforge/Miniconda (or give --conda /path/to/conda)"
say "conda: $CONDA"

SOLVER=()
if [ "$(basename "$CONDA")" = "conda" ] && "$CONDA" create --help 2>/dev/null | grep -q -- "--solver" \
   && "$CONDA" list -n base 2>/dev/null | grep -q "conda-libmamba-solver"; then
    SOLVER=(--solver=libmamba)
fi

if [ -z "$PREFIX" ]; then
    base="$("$CONDA" info --base 2>/dev/null || true)"
    envs_dir="$("$CONDA" config --show envs_dirs 2>/dev/null | sed -n 's/^ *- *//p' | head -1 || true)"
    [ -n "$envs_dir" ] || envs_dir="$base/envs"
    [ -n "$envs_dir" ] && [ "$envs_dir" != "/envs" ] || die "cannot find the conda envs folder: use -p PREFIX"
    PREFIX="$envs_dir/$ENV_NAME"
fi
PREFIX="$(mkdir -p "$(dirname "$PREFIX")" && cd "$(dirname "$PREFIX")" && pwd)/$(basename "$PREFIX")"
say "environment: $PREFIX"

# ------------------------------------------------------------------ 1. the environment
PKGS=("python=$PYTHON_VERSION" "numpy>=1.20" "scipy>=1.10" "sisl>=0.14" "tabulate>=0.9" "phonopy>=2.20"
      matplotlib pip)
[ "$WITH_PYSCF" -eq 1 ] && PKGS+=("pyscf>=2.6")
[ "$WITH_GPAW" -eq 1 ] && PKGS+=("gpaw>=24" ase)
[ "$WITH_PAOFLOW" -eq 1 ] && PKGS+=(mpi4py openmpi pandas psutil)

if [ -d "$PREFIX/conda-meta" ] && [ "$RECREATE" -eq 1 ]; then
    say "removing the existing environment"
    run "$CONDA" env remove -y -p "$PREFIX"
fi
if [ -d "$PREFIX/conda-meta" ]; then
    say "the environment exists: only the interface files, commands and module are updated (--recreate to rebuild)"
else
    say "creating the environment (conda-forge)"
    run "$CONDA" create -y "${SOLVER[@]}" -p "$PREFIX" -c conda-forge --override-channels "${PKGS[@]}"
    if [ "$WITH_PAOFLOW" -eq 1 ]; then
        say "installing PAOFLOW"
        if [ -n "$PAOFLOW_SRC" ]; then
            run "$PREFIX/bin/python" -m pip install --no-deps "$PAOFLOW_SRC"
        else
            run "$PREFIX/bin/python" -m pip install PAOFLOW
        fi
    fi
fi
PY="$PREFIX/bin/python"

# ------------------------------------------------------------------ 2. GPAW setups
SETUPS="$PREFIX/share/gpaw-setups"
if [ "$WITH_GPAW_DATA" -eq 1 ]; then
    if [ -d "$SETUPS" ] && ls "$SETUPS"/gpaw-setups-* >/dev/null 2>&1; then
        say "GPAW setups already in $SETUPS"
    else
        say "downloading the GPAW PAW setups to $SETUPS"
        run mkdir -p "$SETUPS"
        run "$PREFIX/bin/gpaw" install-data --no-register "$SETUPS" || \
            echo "install.sh: warning: the GPAW setups could not be downloaded; run later: $PREFIX/bin/gpaw install-data --no-register $SETUPS" >&2
    fi
fi
setup_path() {    # the setups folder that gpaw install-data created (gpaw-setups-<version>)
    ls -d "$SETUPS"/gpaw-setups-* 2>/dev/null | sort | tail -1
}

# ------------------------------------------------------------------ 3. the interface and its commands
SHARE="$PREFIX/share/wtb_interfaces"
say "installing the interface files in $SHARE"
run rm -rf "$SHARE/source" "$SHARE/bin"
run mkdir -p "$SHARE/bin" "$SHARE/doc"
run cp -r "$HERE/source" "$SHARE/source"
run cp "$HERE/wtb_interfaces.py" "$SHARE/"
[ -f "$HERE/README.md" ] && run cp "$HERE/README.md" "$SHARE/doc/"
[ -f "$HERE/docs/manual/wtb_interfaces_manual.pdf" ] && run cp "$HERE/docs/manual/wtb_interfaces_manual.pdf" "$SHARE/doc/"
[ -d "$HERE/patches" ] && run rm -rf "$SHARE/patches" && run cp -r "$HERE/patches" "$SHARE/patches"
run find "$SHARE/source" -name "__pycache__" -prune -exec rm -rf {} +

GPAW_ENV=""
if [ "$WITH_GPAW" -eq 1 ]; then
    GPAW_ENV='[ -n "${GPAW_SETUP_PATH:-}" ] || { for d in "'"$SETUPS"'"/gpaw-setups-*; do [ -d "$d" ] && export GPAW_SETUP_PATH="$d"; done; }'
fi

write_wrapper() {    # write_wrapper NAME TARGET.py
    local f="$SHARE/bin/$1"
    if [ "$DRY_RUN" -eq 1 ]; then echo "+ write $f -> $2"; return; fi
    cat > "$f" <<EOF
#!/bin/sh
# wtb_interfaces $VERSION: $1 (installed by install.sh)
$GPAW_ENV
exec "$PY" "$2" "\$@"
EOF
    chmod +x "$f"
}

COMMANDS=()
for s in "$HERE"/source/*.py; do
    name="$(basename "$s" .py)"
    [ "$name" = "wtb_formfactor" ] && continue          # a module, not a command
    write_wrapper "$name" "$SHARE/source/$name.py"
    COMMANDS+=("$name")
done
write_wrapper wtb-interfaces "$SHARE/wtb_interfaces.py"
COMMANDS+=(wtb-interfaces)
if [ "$DRY_RUN" -eq 0 ]; then              # wtb-python: the Python of the environment (for pyscf2wtb.export, ...)
    cat > "$SHARE/bin/wtb-python" <<EOF
#!/bin/sh
# wtb_interfaces $VERSION: the Python of the environment, with pyscf2wtb/gpaw2wtb importable
$GPAW_ENV
exec "$PY" "\$@"
EOF
    chmod +x "$SHARE/bin/wtb-python"
fi
COMMANDS+=(wtb-python)

say "linking the commands into $PREFIX/bin"
for c in "${COMMANDS[@]}"; do run ln -sf "$SHARE/bin/$c" "$PREFIX/bin/$c"; done
if [ -n "$LINK_DIR" ]; then
    say "linking the commands into $LINK_DIR"
    run mkdir -p "$LINK_DIR"
    for c in "${COMMANDS[@]}"; do run ln -sf "$SHARE/bin/$c" "$LINK_DIR/$c"; done
fi

# ------------------------------------------------------------------ 4. importable converters, activation
if [ "$DRY_RUN" -eq 0 ]; then
    SITE="$("$PY" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')"
    echo "$SHARE/source" > "$SITE/wtb_interfaces.pth"
    mkdir -p "$PREFIX/etc/conda/activate.d" "$PREFIX/etc/conda/deactivate.d"
    {
        echo "export WTB_INTERFACES_HOME=\"$SHARE\""
        [ -n "$GPAW_ENV" ] && echo 'if [ -z "${GPAW_SETUP_PATH:-}" ]; then for d in "'"$SETUPS"'"/gpaw-setups-*; do [ -d "$d" ] && export GPAW_SETUP_PATH="$d" WTB_SET_GPAW_SETUP_PATH=1; done; fi'
    } > "$PREFIX/etc/conda/activate.d/wtb_interfaces.sh"
    cat > "$PREFIX/etc/conda/deactivate.d/wtb_interfaces.sh" <<'EOF'
unset WTB_INTERFACES_HOME
if [ -n "${WTB_SET_GPAW_SETUP_PATH:-}" ]; then unset GPAW_SETUP_PATH WTB_SET_GPAW_SETUP_PATH; fi
EOF
else
    echo "+ write wtb_interfaces.pth and the conda activate.d/deactivate.d scripts"
fi

# ------------------------------------------------------------------ 5. Environment Modules
have_modules() {
    [ -n "${MODULESHOME:-}" ] || [ -n "${LMOD_CMD:-}" ] || command -v modulecmd >/dev/null 2>&1 || \
        declare -F module >/dev/null 2>&1 || [ -d /usr/share/modules ] || [ -d /etc/environment-modules ]
}
MODFILE=""
if [ "$MODULE" = auto ] && have_modules; then
    if [ -z "$MODULE_DIR" ]; then
        IFS=: read -r -a mpaths <<< "${MODULEPATH:-}"
        for d in "${mpaths[@]}"; do
            case "$d" in *'$'*|"") continue ;; esac
            if [ -d "$d" ] && [ -w "$d" ]; then MODULE_DIR="$d"; break; fi
        done
    fi
    MODULE_FALLBACK=0
    if [ -z "$MODULE_DIR" ]; then MODULE_DIR="$PREFIX/share/modulefiles"; MODULE_FALLBACK=1; fi
    MODFILE="$MODULE_DIR/$MODULE_NAME"
    say "Environment Modules found: writing the modulefile $MODFILE"
    SP="$(setup_path)"; [ -n "$SP" ] || SP="$SETUPS"
    if [ "$DRY_RUN" -eq 0 ]; then
        mkdir -p "$MODULE_DIR"
        {
            cat <<EOF
#%Module1.0
## wtb_interfaces $VERSION (WanTiBEXOS Tools), written by install.sh

proc ModulesHelp { } {
   puts stderr "WanTiBEXOS Tools $VERSION: converters from electronic-structure codes to WanTiBEXOS."
   puts stderr "Commands: wtb-interfaces (menu), aims2wtb, crystal2wtb, siesta2wtb, openmx2wtb, ... (--help on each),"
   puts stderr "          wtb-python (the Python of the environment, with pyscf2wtb/gpaw2wtb importable)."
   puts stderr "Manual: $SHARE/doc/wtb_interfaces_manual.pdf"
}

module-whatis "WanTiBEXOS Tools $VERSION: interfaces from electronic-structure codes to WanTiBEXOS"

set root "$SHARE"
prepend-path PATH "\$root/bin"
setenv WTB_INTERFACES_HOME "\$root"
EOF
            # only the commands enter the PATH (not the Python/MPI of the environment): no conflict with other modules
            if [ "$WITH_GPAW" -eq 1 ]; then
                echo "setenv GPAW_SETUP_PATH \"$SP\""
            fi
        } > "$MODFILE"
    else
        echo "+ write $MODFILE"
    fi
elif [ "$MODULE" = auto ]; then
    say "Environment Modules not found: no modulefile written"
fi

# ------------------------------------------------------------------ check and summary
if [ "$DRY_RUN" -eq 0 ]; then
    say "checking the installation"
    "$PY" - "$WITH_PYSCF" "$WITH_GPAW" "$WITH_PAOFLOW" <<'EOF'
import importlib, sys
want = ["numpy", "scipy", "sisl", "tabulate", "phonopy", "matplotlib"]
for flag, mods in zip(sys.argv[1:], (["pyscf"], ["gpaw", "ase"], ["PAOFLOW", "mpi4py"])):
    if flag == "1":
        want += mods
bad = []
for m in want:
    try:
        mod = importlib.import_module(m)
        print(f"   {m:11s} {getattr(mod, '__version__', 'ok')}")
    except Exception as e:                       # noqa: BLE001
        bad.append(m)
        print(f"   {m:11s} FAILED ({e})")
for m in ("pyscf2wtb", "gpaw2wtb", "wtb_tbfile"):
    print(f"   import {m:11s}", "ok" if importlib.util.find_spec(m) else "NOT FOUND")
sys.exit(1 if bad else 0)
EOF
    "$SHARE/bin/aims2wtb" --help >/dev/null && echo "   aims2wtb --help ok"
fi

cat <<EOF

WanTiBEXOS Tools $VERSION installed in $PREFIX
  menu:      wtb-interfaces
  commands:  ${COMMANDS[*]}
  manual:    $SHARE/doc/wtb_interfaces_manual.pdf

Use them from any folder in one of these ways:
  conda activate $PREFIX
  export PATH="$SHARE/bin:\$PATH"        (no activation needed; add it to ~/.bashrc)
EOF
[ -n "$LINK_DIR" ] && echo "  (they are also linked in $LINK_DIR)"
if [ -n "$MODFILE" ]; then
    if [ "${MODULE_FALLBACK:-0}" -eq 1 ]; then
        cat <<EOF
  module use $MODULE_DIR && module load $MODULE_NAME
     (no writable folder in MODULEPATH: to make it available to everybody, copy $MODFILE
      into a system modulefiles folder, e.g. sudo cp $MODFILE /usr/share/modules/modulefiles/)
EOF
    else
        echo "  module load $MODULE_NAME"
    fi
fi
echo "Scripts that call pyscf2wtb.export / gpaw2wtb.export: run them with wtb-python."
