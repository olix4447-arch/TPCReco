# shu_settings.sh - common settings of the shu_tools scripts (sourced, not executed)
#
# Change the paths here if they differ. Every variable can also come from the environment, e.g.:
#   DATADIR=/home/jovyan/HIgS_2026/E984 ./02_run_v2.sh -c 0

# --- image without its own ROOT (AlmaLinux 9 JupyterLab): LCG environment and the build made with it ----
# Skipped in the ELITPC image (/opt/root), after "source env_lcg.sh", or with TPCRECO_BUILD set by the user.
if [ -z "${TPCRECO_BUILD:-}" ] && [ ! -d /opt/root ] && ! command -v root-config >/dev/null 2>&1 \
   && [ -r /cvmfs/sft.cern.ch/lcg/views/LCG_107a/x86_64-el9-gcc14-opt/setup.sh ]; then
    echo "No ROOT in this image: loading the LCG environment (env_lcg.sh), this can take a few minutes..." >&2
    source "$(dirname "${BASH_SOURCE[0]}")/env_lcg.sh"
fi

# --- paths ----------------------------------------------------------------------------------------
: "${TPCRECO_SRC:=/home/jovyan/HIgS_analysis/TPCReco_develAK}"   # devel_AK sources with the shuAnalysis patch
: "${TPCRECO_BUILD:=${TPCRECO_SRC}/build}"                       # build directory = install directory
: "${TPCRECO_BIN:=${TPCRECO_BUILD}/bin}"
: "${DATADIR:=/home/jovyan/HIgS_2026/E985}"                       # GRAW files
: "${OUTDIR:=/home/jovyan/HIgS_analysis/shu_output}"              # results and logs

# --- run ------------------------------------------------------------------------------------------
: "${RUNID:=20260812121341}"          # YYYYMMDDHHMMSS (from the file names: 2026-08-12T12:13:41)
: "${TAG:=$(basename "${DATADIR}")}"  # prefix of the output names, default: name of the data directory (E985)
: "${MS:=2000}"                       # grawls: files of one chunk differ in time by less than MS [ms]
: "${SEED:=12345}"                    # TRandom3 seed of the 2D point dithering (shu, hybrid); 0 = time(NULL)

# --- environment ----------------------------------------------------------------------------------
export LC_ALL="${LC_ALL:-C.UTF-8}"
SHU_TOOLS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${RECO_PROFILES:=${SHU_TOOLS_DIR}/reco_profiles.conf}"
ALGORITHMS="standard shu hybrid prefilter"  # values of --reconstruction.algorithm (prefilter: only in build_prefilter)

# run file of the repository (provides input.geometryFile, conditions, beamParameters)
run_json_path() {
    local r="$1"
    local d="${TPCRECO_SRC}/resources/HIgS_2026_runs"       # devel_AK since 2026-12
    [ -d "$d" ] || d="${TPCRECO_SRC}/Analysis/python/HIgS_2026_runs" # older sources
    echo "${d}/${r:0:4}-${r:4:2}-${r:6:2}T${r:8:2}-${r:10:2}-${r:12:2}.json"
}

# --- layout of OUTDIR (functions: DATADIR and OUTDIR can still change with the options -D and -o) --------
#   runs_<ENERGY>/<RUNID>/  results of one run (ENERGY: DATADIR name up to the first "_", E826_110 -> E826)
#   all_<TAG>/              sum of all runs           tpcWebGUI/       GUI work directories, logs and pid/
#   mc/                     Monte Carlo               tests/, archive/ old tests and copies
# the 9.84 MeV results (E985) are in ANALYSIS_984, unless OUTDIR was changed
: "${ANALYSIS_984:=/home/jovyan/HIgS_analysis/Analys984MeV}"
run_dir() { local t o="$OUTDIR"; t=$(basename "$DATADIR"); t="${t%%_*}"; [ "$t" = E985 ] && [ "$OUTDIR" = /home/jovyan/HIgS_analysis/shu_output ] && o="$ANALYSIS_984"; echo "${o}/runs_${t}/$1"; }
gui_dir() { echo "${OUTDIR}/tpcWebGUI"; }

# libtensorflow.so (MLReconstruction) must be found by tpcReco / tpcWebGUI
setup_libraries() {
    if ldd "${TPCRECO_BIN}/tpcReco" 2>/dev/null | grep -q "libtensorflow.so => not found"; then
        local tfdir=""
        if [ -n "${TENSORFLOW_ROOT:-}" ] && [ -f "${TENSORFLOW_ROOT}/lib/libtensorflow.so" ]; then
            tfdir="${TENSORFLOW_ROOT}/lib"
        else
            tfdir=$(ls -d /opt/soft/tensorflow-*/lib 2>/dev/null | tail -1)
        fi
        [ -n "$tfdir" ] && export LD_LIBRARY_PATH="${tfdir}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
    fi
}

# GRAW files of one chunk (comma separated); empty on error
chunk_files() {
    if ldd "${TPCRECO_BIN}/grawls" 2>&1 | grep -qE "not found|No such file"; then
        echo "ERROR: ${TPCRECO_BIN}/grawls does not run in this image (missing libraries), see README.md:" >&2
        ldd "${TPCRECO_BIN}/grawls" 2>&1 | grep -E "not found|No such file" | head -3 >&2
        return 1
    fi
    "${TPCRECO_BIN}/grawls" --input "${RUNID}" --ms "${MS}" --directory "${DATADIR}" --separator , --chunk "$1" 2>/dev/null
}

# TPCReco configuration from a run file HIgS_2026_runs/*.json. That file is a tpcWebGUI "data set":
# it holds logbook metadata (name, description, run.*) unknown to the TPCReco option parser
# ("Input ptree contains node 'run.beam_on' of unknown type!" and tpcReco stops).
# Only the TPCReco option groups are kept; input.dataFile (paths on /scratch_hdd) is removed,
# the scripts give the files.
make_reco_config() {
    local runjson="$1" out="$2"
    python3 - "$runjson" "$out" <<'PYEOF'
import json, sys
src, out = sys.argv[1], sys.argv[2]
cfg = json.load(open(src))
groups = ("input", "conditions", "beamParameters", "pedestal", "hitFilter", "eventFilter", "reconstruction")
clean = {k: v for k, v in cfg.items() if k in groups}
clean.get("input", {}).pop("dataFile", None)
json.dump(clean, open(out, "w"), indent=2)
print("TPCReco configuration:", out, "| groups:", ", ".join(clean), "| dropped:", ", ".join(k for k in cfg if k not in groups))
PYEOF
}

# shu / hybrid parameters with a seed: copy of resources/shuAnalysis_config.json;
# perEventSeed=false -> one random stream per run
make_shu_config() {
    local seed="$1" out="$2" perEvent="${3:-false}"
    python3 - "${TPCRECO_BUILD}/resources/shuAnalysis_config.json" "$seed" "$out" "$perEvent" <<'PYEOF'
import json, sys
src, seed, out, perEvent = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4] == "true"
cfg = json.load(open(src))
cfg["random"]["seed"] = seed
cfg["random"]["perEventSeed"] = perEvent
json.dump(cfg, open(out, "w"), indent=2)
PYEOF
}

# --- reconstruction profiles (reco_profiles.conf) -------------------------------------------------
# load_profile NAME -> PROFILE_PORT, PROFILE_ALGO (standard|shu|hybrid), PROFILE_OPTS (array of options)
# Option names are checked against ~/.tpcreco/config/allowedOptions.json (typo = error before the start).
load_profile() {
    local out
    out=$(python3 - "${RECO_PROFILES}" "$1" "${HOME}/.tpcreco/config/allowedOptions.json" <<'PYEOF'
import json, shlex, sys
conf, name, allowedPath = sys.argv[1:4]
lines, buf = [], ""
for raw in open(conf):
    line = raw.rstrip("\n")
    if not buf and line.lstrip().startswith("#"): continue
    if line.rstrip().endswith("\\"):
        buf += line.rstrip()[:-1] + " "; continue
    buf += line
    if buf.strip(): lines.append(buf)
    buf = ""
profiles = {}
for l in lines:
    t = shlex.split(l, comments=True)
    if t: profiles[t[0]] = t[1:]
if name not in profiles:
    sys.exit("profile '%s' not found in %s; available: %s" % (name, conf, ", ".join(profiles)))
t = profiles[name]
if not t or not t[0].isdigit():
    sys.exit("profile '%s': the name must be followed by a PORT (number)" % name)
port, opts = t[0], t[1:]
try:
    allowed = json.load(open(allowedPath))
except Exception:
    allowed = None
algo, errs = "standard", []
for i, o in enumerate(opts):
    if not o.startswith("--"): continue
    key = o[2:]
    if allowed is not None:
        grp, _, opt = key.rpartition(".")
        if opt not in allowed or allowed[opt].get("group", "") != grp:
            errs.append(o)
    if key == "reconstruction.algorithm" and i + 1 < len(opts):
        algo = opts[i + 1]
if errs:
    sys.exit("profile '%s': unknown TPCReco options: %s" % (name, " ".join(errs)))
print(port); print(algo)
for o in opts: print(o)
PYEOF
) || return 1
    mapfile -t _lines <<< "$out"
    PROFILE_PORT="${_lines[0]}"
    PROFILE_ALGO="${_lines[1]}"
    PROFILE_OPTS=("${_lines[@]:2}")
    is_algorithm "${PROFILE_ALGO}" || { echo "profile $1: unknown algorithm ${PROFILE_ALGO} (${ALGORITHMS})" >&2; return 1; }
}

is_algorithm() { [[ " ${ALGORITHMS} " == *" $1 "* ]]; }
uses_shu() { [ "$1" = shu ] || [ "$1" = hybrid ]; }   # algorithms that read reconstruction.shuConfigFile

# has_opt OPTION ITEMS... : is the option among the items (the scripts do not repeat profile options)
has_opt() { local o="$1"; shift; local x; for x in "$@"; do [ "$x" = "$o" ] && return 0; done; return 1; }

# list_profiles: profile names
list_profiles() {
    sed -e '/^\s*#/d' -e '/^\s*$/d' -e '/^\s/d' "${RECO_PROFILES}" | awk '{print $1}' | paste -sd' '
}

die() { echo "ERROR: $*" >&2; exit 1; }
