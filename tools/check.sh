#!/bin/sh
# Last modified: 22 December 2026
# tools/check.sh: the checks that keep new work from breaking what exists.
# Builds opencloth_core (no OpenGL, so it is quick) and runs its tests with
# ctest: the cloth data, the colliders and picking, the solvers against the
# 0.1 demos, and every method's stability (no NaNs, bounded energy). Runs the
# web app's collision and stability tests too when Node.js is installed and
# the web app changed.
#
#   sh tools/check.sh            the core's tests, and the web app's tests if
#                                Node.js is installed
#   sh tools/check.sh --staged   the same for what is staged for a commit; does
#                                nothing when no code changed (the git hooks)
#   sh tools/check.sh --all      also builds everything else (demos and app)
#
# The git hooks in tools/hooks run it before every commit and every patch
# applied with git am. Turn them on once in each clone:
#
#   git config core.hooksPath tools/hooks
#
# Needs CMake and a C++ compiler on the PATH (in Git Bash on Windows too).
# To commit once without the checks: git commit --no-verify.
set -u

say() { printf 'opencloth check: %s\n' "$*"; }
root=$(git rev-parse --show-toplevel) || exit 1
cd "$root" || exit 1

mode=${1:-}
web=no
command -v node >/dev/null 2>&1 && web=yes

if [ "$mode" = "--staged" ]; then
	changed=$(git diff --cached --name-only)
	if ! printf '%s\n' "$changed" | grep -Eq '^(core/|app/|demos/|dep/|v0\.1_demos/|web/|CMakeLists\.txt)'; then
		say "no code changed, nothing to check"
		exit 0
	fi
	# the web app's tests take about two minutes: only when the web app changed
	printf '%s\n' "$changed" | grep -q '^web/app/' || web=skip
fi

if ! command -v cmake >/dev/null 2>&1; then
	say "CMake was not found on the PATH. Install it (https://cmake.org) or commit with --no-verify."
	exit 1
fi

build="$root/build-check"
mkdir -p "$build"
log="$build/check.log"

run() {		# a step whose output is shown only when it fails
	what=$1; shift
	if ! "$@" >"$log" 2>&1; then
		cat "$log"
		say "FAILED: $what"
		exit 1
	fi
}

say "building the core library and its tests"
run "configuring the core" cmake -S core -B "$build" -DCMAKE_BUILD_TYPE=Release
run "building the core" cmake --build "$build" --config Release
say "running the core's tests"
( cd "$build" && ctest -C Release --output-on-failure ) || { say "FAILED: the core's tests (above)"; exit 1; }

case $web in
yes)	say "running the web app's collision and stability tests"
	node web/app/test_collision.mjs >"$log" 2>&1 || { cat "$log"; say "FAILED: the web app's collision test"; exit 1; }
	node web/app/test_collision_pass.mjs >"$log" 2>&1 || { cat "$log"; say "FAILED: the web app's collision pass test"; exit 1; }
	node web/app/test_ipc.mjs >"$log" 2>&1 || { cat "$log"; say "FAILED: the web app's IPC test"; exit 1; }
	node web/app/test_stability.mjs >"$log" 2>&1 || { cat "$log"; say "FAILED: the web app's stability test"; exit 1; } ;;
no)	say "Node.js not found: the web app's test was skipped" ;;
esac

if [ "$mode" = "--all" ]; then
	say "building everything (demos and app)"
	run "configuring everything" cmake -S . -B "$root/build-check-all" -DCMAKE_BUILD_TYPE=Release
	run "building everything" cmake --build "$root/build-check-all" --config Release
fi

say "all checks passed"
