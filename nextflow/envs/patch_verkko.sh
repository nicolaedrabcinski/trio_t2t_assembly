#!/bin/bash
# Verkko 1.4.1 writes scripts with "#!/bin/sh" + "set -e -o pipefail" (3-alignTips.sm).
# On Debian/Ubuntu /bin/sh is dash, which has no pipefail -> splitTipsONT/alignTipsONT fail.
# Upstream bug, fixed in later Verkko releases. Run once after Nextflow builds the env from envs/verkko.yml:
#   envs/patch_verkko.sh ~/tools/nf-conda-envs/env-<hash>  (path is printed by Nextflow: Creating env ... [cache ...])     Idempotent.
set -euo pipefail
ENV=${1:?usage: patch_verkko.sh <verkko env prefix, e.g. ~/tools/nf-conda-envs/env-HASH>}
SM="$ENV/lib/verkko/Snakefiles/3-alignTips.sm"
[ -f "$SM" ] || { echo "not found: $SM" >&2; exit 1; }
# shebang line immediately followed by a pipefail line -> bash
python3 -I - "$SM" <<'PY'
import sys
p = sys.argv[1]
L = open(p).read().split('\n')
n = 0
for i in range(len(L) - 1):
    if L[i] == '#!/bin/sh' and 'pipefail' in L[i + 1]:
        L[i] = '#!/bin/bash'; n += 1
open(p, 'w').write('\n'.join(L))
print(f"{p}: patched {n} shebang(s)")
PY
