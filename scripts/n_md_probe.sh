#!/usr/bin/env bash
set -u

printf 'n_md_probe %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'uname %s\n' "$(uname -srm)"
printf 'CONDA_DEFAULT_ENV %s\n' "${CONDA_DEFAULT_ENV:-unset}"
printf 'AMBERHOME %s\n' "${AMBERHOME:-unset}"

printf '\n[binaries]\n'
for b in tleap antechamber parmchk2 cpptraj sander MMPBSA.py ante-MMPBSA.py parmed pmemd.cuda gmx; do
  p=$(command -v "$b" 2>/dev/null || true)
  printf '%s %s\n' "$b" "${p:-absent}"
done

printf '\n[versions]\n'
python - <<'PY'
import importlib
for m in ("openmm", "parmed", "rdkit", "numpy", "scipy"):
    try:
        mod = importlib.import_module(m)
        print(m, getattr(mod, "__version__", "unknown"))
    except Exception as exc:
        print(m, "absent", type(exc).__name__)
PY

printf '\n[openmm_platforms]\n'
python - <<'PY'
try:
    from openmm import Platform
    for i in range(Platform.getNumPlatforms()):
        p = Platform.getPlatform(i)
        print(p.getName(), p.getSpeed())
except Exception as exc:
    print("platform_query_failed", type(exc).__name__, exc)
PY

printf '\n[cuda_context]\n'
python - <<'PY'
try:
    from openmm import Platform, System, VerletIntegrator, Context
    from openmm.unit import femtosecond
    plat = Platform.getPlatformByName("CUDA")
    sysm = System()
    sysm.addParticle(1.0)
    ctx = Context(sysm, VerletIntegrator(1.0 * femtosecond), plat, {"Precision": "mixed"})
    print("platform", ctx.getPlatform().getName())
    for key in ctx.getPlatform().getPropertyNames():
        print(key, ctx.getPlatform().getPropertyValue(ctx, key))
    del ctx
except Exception as exc:
    print("cuda_context_failed", type(exc).__name__, exc)
PY

printf '\n[ion_frcmod]\n'
if [ -n "${AMBERHOME:-}" ] && [ -d "$AMBERHOME/dat/leap/parm" ]; then
  ls -1 "$AMBERHOME/dat/leap/parm" | grep -i '^frcmod\.ions' || printf 'no frcmod.ions files matched\n'
else
  printf 'AMBERHOME/dat/leap/parm not readable\n'
fi

printf '\n[leaprc]\n'
if [ -n "${AMBERHOME:-}" ] && [ -d "$AMBERHOME/dat/leap/cmd" ]; then
  ls -1 "$AMBERHOME/dat/leap/cmd" | grep -iE 'protein|water|gaff' || printf 'no leaprc matched\n'
else
  printf 'AMBERHOME/dat/leap/cmd not readable\n'
fi

printf '\n[parmed_add1264_help]\n'
printf 'help add12_6_4\nquit\n' | parmed 2>&1 | sed -n '1,40p' || printf 'parmed help failed\n'

printf '\n[parmed_1264_tables]\n'
python - <<'PY'
try:
    from parmed.tools import add1264
    table = getattr(add1264, "DEFAULT_C4_PARAMS", None)
    if isinstance(table, dict):
        for key in sorted(table):
            entry = table[key]
            zn = entry.get("Zn2") if isinstance(entry, dict) else None
            print(key, "entries", len(entry) if hasattr(entry, "__len__") else "?", "Zn2", zn)
    else:
        print("DEFAULT_C4_PARAMS absent")
except Exception as exc:
    print("add1264_query_failed", type(exc).__name__, exc)
PY

printf '\n[nvidia_smi]\n'
if command -v nvidia-smi >/dev/null 2>&1; then nvidia-smi; else printf 'nvidia-smi absent\n'; fi

printf '\n[memory]\n'
grep -E '^(MemTotal|MemAvailable|SwapTotal)' /proc/meminfo
printf 'nproc %s\n' "$(nproc)"
printf 'tmpdir %s\n' "${TMPDIR:-/tmp}"
df -h "${TMPDIR:-/tmp}" | tail -n 1
