#!/bin/sh
# Last modified: 23 December 2026
# tools/check_gpu_web.sh: runs the web app's GPU checks (web/test_gpu_blocks.html,
# #74) in headless Chrome on its software WebGL2 (SwiftShader), and prints
# what the page printed. Exits with 1 if a check failed.
#   sh tools/check_gpu_web.sh                    the checks
#   sh tools/check_gpu_web.sh "noblend=1"        without blending (the fallback)
# CHROME names the browser (default: google-chrome); PORT the local server's port.
cd "$(dirname "$0")/../web" || exit 1
CHROME=${CHROME:-google-chrome}
PORT=${PORT:-8765}
python3 -m http.server "$PORT" --bind 127.0.0.1 >/dev/null 2>&1 &
SERVER=$!
trap 'kill $SERVER 2>/dev/null' EXIT
sleep 1
"$CHROME" --headless=new --no-sandbox --disable-gpu-sandbox --use-angle=swiftshader --enable-unsafe-swiftshader \
	--virtual-time-budget=120000 --dump-dom "http://127.0.0.1:$PORT/test_gpu_blocks.html?$1" 2>/dev/null > /tmp/opencloth_gpu_web.html
python3 - <<'PY'
import html, re, sys
s = open('/tmp/opencloth_gpu_web.html', encoding='utf-8').read()
m = re.search(r'<pre id="out">(.*?)</pre>', s, re.S)
print(html.unescape(m.group(1)) if m else 'the page printed nothing')
sys.exit(0 if 'all checks passed' in s else 1)
PY
