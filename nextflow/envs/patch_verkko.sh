#!/bin/bash
# Verkko 1.4.1 writes scripts with "#!/bin/sh" + "set -e -o pipefail" (3-alignTips.sm).
# On Debian/Ubuntu /bin/sh is dash, which has no pipefail -> splitTipsONT/alignTipsONT fail.
# Upstream bug; re-run this after (re)creating the t2t_assembly env. Idempotent.
set -euo pipefail
ENV=${1:-$HOME/tools/miniconda3/envs/t2t_assembly}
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
