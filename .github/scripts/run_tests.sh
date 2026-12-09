#!/bin/bash
#
# self (default): compiles and runs every C++ self-test in code_library under AddressSanitizer and
#                 UndefinedBehaviorSanitizer, then runs every Python file
# stress:         does the same for every test in stress_tests, then reports library files without a stress test
# both modes also run the repository checks listed under Checks in CONTRIBUTING.md
#
# Reports all failures instead of stopping at the first one.
#
# Usage: .github/scripts/run_tests.sh [self|stress]       (override the compiler with CXX=...)
#        STRESS_SEED / STRESS_SCALE are passed through to the stress tests, see stress_tests/common.h
#        JOBS=n             run n tests at a time (default: all cores)
#        BUILD=fast         -O2 without sanitizers, for high-iteration runs where wrong answers, not UB, are the target
#        CHANGED_SINCE=ref  only run tests whose library file, stress test or a library file that stress test includes
#                           changed since ref, everything when a shared file changed or ref is unknown
#        TEST_BUDGET=s      fail tests that pass but take longer than s seconds, so slow tests cannot pile up
#        COMPILE_ONLY=1     build the C++ tests without running them, with BUILD=fast to catch warnings only -O2 raises
#
set -uo pipefail

MODE="${1:-self}"
[[ "$MODE" == "self" || "$MODE" == "stress" ]] || { echo "usage: $0 [self|stress]"; exit 2; }

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
CXX="${CXX:-g++}"
PYTHON="${PYTHON:-python3}"
TEST_TIMEOUT="${TEST_TIMEOUT:-300}"
TEST_BUDGET="${TEST_BUDGET:-0}"
JOBS="${JOBS:-$(nproc)}"
BUILD_MODE="${BUILD:-sanitize}"
COMPILE_ONLY="${COMPILE_ONLY:-}"
[[ "$BUILD_MODE" == "sanitize" || "$BUILD_MODE" == "fast" ]] || { echo "BUILD must be sanitize or fast"; exit 2; }

# Sanitizers abort on the first error so UB fails the test, the glibc++ assertions catch out of range container access
# _FORTIFY_SOURCE is pinned because Ubuntu's gcc enables it by default and other builds don't,
# and it adds warnings (unused scanf results) that -Werror turns into CI-only failures
# -U first: Ubuntu defines it built in, redefining to another value is itself an error under -Werror
SAN_FLAGS=(-O1 -g -fno-omit-frame-pointer "-fsanitize=address,undefined" -fno-sanitize-recover=all -Wall -Wextra -Werror -U_FORTIFY_SOURCE -D_FORTIFY_SOURCE=3)
# GCC 16's bits/stdc++.h no longer includes <cassert>, and this flag drops it from older GCC's too
NO_BITS_ASSERT=-D_GLIBCXX_NO_ASSERT
CXXFLAGS=(-std=c++17 "${SAN_FLAGS[@]}" -D_GLIBCXX_ASSERTIONS "$NO_BITS_ASSERT")
[[ "$BUILD_MODE" == "fast" ]] && CXXFLAGS=(-std=c++17 -O2 -Wall -Wextra -Werror -U_FORTIFY_SOURCE -D_FORTIFY_SOURCE=3 "$NO_BITS_ASSERT")
export UBSAN_OPTIONS="print_stacktrace=1"

# Self-tests that cannot run in CI, with the reason
SKIP=(
    "code_library/hacking/anti_double_hash.cpp"  # the self-test runs a full collision search, ~150 s under sanitizers
)

# Library files that intentionally have no stress test yet, with the reason
STRESS_SKIP=(
)

# Files quoting outside code verbatim, kept diffable against their source
STYLE_SKIP=(
    "stress_tests/graphs/edge_coloring.cpp"  # KACTL EdgeColoring.h as a second reference
    "stress_tests/graphs/stable_marriage.cpp"  # the original Library implementation as a second reference
)

# Changing any of these can affect every test, so CHANGED_SINCE then runs everything
SHARED=(
    "stress_tests/common.h"
    "stress_tests/python/stress.py"
    ".github/scripts/run_tests.sh"
    ".github/workflows/ci.yml"
)

# Contest judges usually give 8 MB of stack, tests must pass with it
ulimit -s 8192

if [[ -z "${RUN_TESTS_WORKER:-}" ]]; then
    BUILD_DIR="$(mktemp -d)"
    trap 'rm -rf "$BUILD_DIR"' EXIT
    export BUILD_DIR
fi

passed=0 failed=0 skipped=0
failures=()

contains(){  # value, array elements...
    local value="$1" item
    shift
    for item in "$@"; do [[ "$item" == "$value" ]] && return 0; done
    return 1
}

report_failure(){  # file, reason, log
    printf 'FAIL\t%s\t%s\n' "$1" "$2" >> "$BUILD_DIR/results"
    echo "FAIL  $1  ($2)"
    if [[ -n "${GITHUB_ACTIONS:-}" ]]; then
        echo "::group::log for $1"; tail -n 60 "$3"; echo "::endgroup::"
        echo "::error file=$1::$2"
    else
        tail -n 30 "$3" | sed 's/^/      /'
    fi
}

run_one(){  # repo relative path
    local rel="$1" src="$ROOT/$1" exe log start secs rc link=()
    exe="$BUILD_DIR/$(echo "$rel" | tr '/' '_').out"
    log="$exe.log"

    if contains "$rel" "${SKIP[@]}"; then
        echo "SKIP  $rel"
        printf 'SKIP\t%s\t\n' "$rel" >> "$BUILD_DIR/results"
        return
    fi

    if [[ -n "$COMPILE_ONLY" && "$rel" == *.py ]]; then
        printf 'SKIP\t%s\t\n' "$rel" >> "$BUILD_DIR/results"
        return
    fi

    start=$(date +%s)
    if [[ "$rel" == *.py ]]; then
        timeout "$TEST_TIMEOUT" "$PYTHON" "$src" < /dev/null > "$log" 2>&1
        rc=$?
    else
        # A test can ask for extra libraries with a line like: // LINK: -lgmpxx -lgmp
        read -ra link <<< "$(sed -n 's|^// LINK: *||p' "$src")"
        local compile=("$CXX" "${CXXFLAGS[@]}" -o "$exe" "$src" "${link[@]}")
        if ! "${compile[@]}" > "$log" 2>&1; then
            report_failure "$rel" "compile error" "$log"
            return
        fi
        if [[ -n "$COMPILE_ONLY" ]]; then
            echo "ok    $rel  (compiled)"
            printf 'OK\t%s\t\n' "$rel" >> "$BUILD_DIR/results"
            return
        fi
        timeout "$TEST_TIMEOUT" "$exe" < /dev/null >> "$log" 2>&1
        rc=$?
    fi
    secs=$(( $(date +%s) - start ))

    if [[ $rc -eq 124 ]]; then
        report_failure "$rel" "timed out after ${TEST_TIMEOUT}s" "$log"
    elif [[ $rc -ne 0 ]]; then
        report_failure "$rel" "exit code $rc" "$log"
    elif [[ $TEST_BUDGET -gt 0 && $secs -gt $TEST_BUDGET ]]; then
        report_failure "$rel" "passed but took ${secs}s, over the ${TEST_BUDGET}s budget" "$log"
    else
        echo "ok    $rel  (${secs}s)"
        printf 'OK\t%s\t\n' "$rel" >> "$BUILD_DIR/results"
    fi
}

check_coverage(){
    local lib base missing=()
    while IFS= read -r lib; do
        contains "$lib" "${STRESS_SKIP[@]}" && continue
        base="stress_tests/${lib#code_library/}"
        base="${base%.*}"
        [[ -e "$base.cpp" || -e "$base.py" ]] || missing+=("$lib")
    done < <(find code_library -type f \( -name '*.cpp' -o -name '*.py' \) | sort)

    echo "stress test coverage: ${#missing[@]} library files without a stress test"
    [[ ${#missing[@]} -eq 0 ]] && return
    printf '  missing: %s\n' "${missing[@]}"
    failed=$((failed + ${#missing[@]}))
    failures+=("${missing[@]/%/ (no stress test)}")
}

check_readme(){
    local lib index missing=()
    index="$(grep -E '^ *- \[' README.md)"  # index entries, not prose links
    while IFS= read -r lib; do
        grep -qF "($lib)" <<< "$index" || missing+=("$lib")
    done < <(find code_library -type f \( -name '*.cpp' -o -name '*.py' \) | sort)

    echo "readme index: ${#missing[@]} library files not linked from README.md"
    [[ ${#missing[@]} -eq 0 ]] && return
    printf '  missing: %s\n' "${missing[@]}"
    failed=$((failed + ${#missing[@]}))
    failures+=("${missing[@]/%/ (not in README index)}")
}

script_crashed(){  # a check script that exits non-zero printed only part of its findings, so the check fails
    echo "  crashed: $1"
    failed=$((failed + 1))
    failures+=("$1 (check script crashed)")
}

check_index_descriptions(){  # an index entry's description says what the template is for in at most 50 characters
    local long
    long="$(python3 - <<'PY'
import re
for line in open('README.md', encoding='utf-8'):
    m = re.match(r'\s*- \[[^\]]+\]\((code_library/[^)]+)\)(.*)$', line.rstrip('\n'))
    if not m:
        continue
    d = re.match(r' - (.*?)(?: \[✓\]\(.*)?$', m.group(2))
    if not d or not d.group(1).strip():
        print(f"{m.group(1)} (no description)")
    elif len(d.group(1)) > 50:
        print(f"{m.group(1)} ({len(d.group(1))} characters)")
PY
)" || script_crashed "index descriptions"
    local count=0
    [[ -n "$long" ]] && count=$(grep -c . <<< "$long")
    echo "index descriptions: $count README index entries without a description or over 50 characters"
    [[ $count -eq 0 ]] && return
    sed 's/^/  bad: /' <<< "$long"
    failed=$((failed + count))
    while IFS= read -r line; do failures+=("$line (index description)"); done <<< "$long"
}

check_judge_marks(){  # a template carries a README ✓ exactly when a judge test's first library include is that template
    local file lib line target tested=() bad=()
    while IFS= read -r file; do
        lib="$(grep -m1 -oP '#include "(\.\./)+\Kcode_library/[^"]+' "$file")"
        [[ -n "$lib" ]] && tested+=("$lib")
    done < <(git ls-files -co --exclude-standard 'judge_tests/*.cpp')

    while IFS= read -r lib; do
        # Index entries only: prose, like the How To Use example, may link a template too
        line="$(grep -F "($lib)" README.md | grep -E '^ *- \[' | head -1)"
        target="$(grep -oP '\[✓\]\(\K[^)]+' <<< "$line")"
        if contains "$lib" "${tested[@]}"; then
            [[ -n "$target" && -f "$target" ]] || bad+=("$lib")
        elif [[ -n "$target" ]]; then
            bad+=("$lib")
        fi
    done < <(find code_library -type f \( -name '*.cpp' -o -name '*.py' \) | sort)

    echo "judge marks: ${#bad[@]} index entries whose ✓ disagrees with judge_tests"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (judge mark)}")
}

check_practice(){  # practice/ holds exactly the solutions linked from the practice sections
    local file tracked present linked bad=()
    # A new untracked solution is not yet linked: /verdict runs this suite before commit_one.py adds its entry
    tracked="$(git ls-files 'practice/*.cpp' 'practice/*.py' | sort)"
    present="$(git ls-files -co --exclude-standard 'practice/*.cpp' 'practice/*.py' | sort)"
    linked="$(grep -ohP '\]\(\.\./\.\./\Kpractice/[^) ]+' code_library/*/README.md | sort -u)"
    while IFS= read -r file; do
        [[ -n "$file" ]] && bad+=("$file (no practice section links it)")
    done < <(comm -23 <(echo "$tracked") <(echo "$linked"))
    while IFS= read -r file; do
        [[ -n "$file" ]] && bad+=("$file (linked but no such file)")
    done < <(comm -13 <(echo "$present") <(echo "$linked"))

    echo "practice links: ${#bad[@]} solutions and practice section links that disagree"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]}")
}

check_practice_titles(){  # a title not in Latin script is left out, so every entry reads in the README
    local bad
    bad="$(python3 - <<'PY'
import glob, re, unicodedata
for path in sorted(glob.glob('code_library/*/README.md')):
    for number, line in enumerate(open(path, encoding='utf-8'), 1):
        m = re.match(r'- \[(.+?) - (.*)\]\(', line)
        if m and any(c.isalpha() and 'LATIN' not in unicodedata.name(c, '') for c in m.group(2)):
            print(f'{path}:{number}: {m.group(1)}')
PY
)" || script_crashed "practice titles"
    local count=0
    [[ -n "$bad" ]] && count=$(grep -c . <<< "$bad")
    echo "practice titles: $count practice entries with a title not in Latin script"
    [[ $count -eq 0 ]] && return
    sed 's/^/  bad: /' <<< "$bad"
    failed=$((failed + count))
    while IFS= read -r line; do failures+=("$line (practice titles)"); done <<< "$bad"
}

check_practice_copies(){  # a problem listed under several templates keeps one title and URL, so its copies cannot drift apart
    local drift
    drift="$(python3 - <<'PY'
import collections, glob, re
seen = collections.defaultdict(set)
for path in glob.glob('code_library/*/README.md'):
    for line in open(path, encoding='utf-8'):
        m = re.match(r'- \[(.+?)(?: - (.*))?\]\((\S+)\)', line)
        if m:
            seen[m.group(1)].add((m.group(2), m.group(3)))
for problem, copies in sorted(seen.items()):
    if len(copies) > 1:
        print(problem)
PY
)" || script_crashed "practice copies"
    local count=0
    [[ -n "$drift" ]] && count=$(grep -c . <<< "$drift")
    echo "practice copies: $count problems listed with different titles or URLs"
    [[ $count -eq 0 ]] && return
    sed 's/^/  drift: /' <<< "$drift"
    failed=$((failed + count))
    while IFS= read -r line; do failures+=("$line (practice copies)"); done <<< "$drift"
}

check_order(){  # practice entries and README index siblings in natural order: case-insensitive, numbers by value
    local out bad=()
    out="$(python3 .github/scripts/check_order.py)" || script_crashed "check_order.py"
    [[ -n "$out" ]] && mapfile -t bad <<< "$out"

    echo "order: ${#bad[@]} practice or index entries out of natural order"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (order)}")
}

check_practice_toc(){  # each practice README's table of contents matches its sections
    local stale count=0
    stale="$(python3 .github/scripts/practice_toc.py --check)" || script_crashed "practice_toc.py"
    [[ -n "$stale" ]] && count=$(grep -c . <<< "$stale")
    echo "practice toc: $count practice READMEs whose table of contents is stale"
    [[ $count -eq 0 ]] && return
    sed 's/^/  stale: /' <<< "$stale"
    echo "  run: python3 .github/scripts/practice_toc.py"
    failed=$((failed + count))
    while IFS= read -r line; do failures+=("$line (practice toc)"); done <<< "$stale"
}

check_old_judges(){  # POJ, UVa and HDU judge C++11 and SPOJ C++14, so each solution must build as its judge's standard; linking at -O0 catches static constexpr members that lack a definition
    local files bad=()
    files="$(git ls-files -co --exclude-standard 'practice/*/poj_*.cpp' 'practice/*/uva_*.cpp' 'practice/*/hdu_*.cpp' 'practice/*/spoj_*.cpp')"
    # A full check takes minutes, so pushes check only the solutions they touch
    if [[ -n "${CHANGED_SINCE:-}" ]] && git cat-file -e "${CHANGED_SINCE}^{commit}" 2> /dev/null; then
        files="$(grep -xFf <(changed_files) <<< "$files")"
    fi
    # GCC flags some C++17 features, like namespace a::b, only under -Wpedantic; its other warnings, like __int128, stay warnings
    mapfile -t bad < <(grep . <<< "$files" | xargs -r -P "$JOBS" -I{} \
        sh -c 'case "${1##*/}" in spoj_*) std="-std=c++14";; *) std="-std=c++11 -Wpedantic -Werror=c++14-extensions -Werror=c++17-extensions";; esac
            "$0" $std -D_GLIBCXX_NO_ASSERT -O0 "$1" -o /dev/null 2>/dev/null || echo "$1"' "$CXX" {})

    echo "old judges: ${#bad[@]} of $(grep -c . <<< "$files") POJ, UVa, HDU or SPOJ solutions do not build as C++11, or C++14 for SPOJ"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (not C++11, or C++14 for SPOJ)}")
}

check_cpp20(){  # every practice solution copies fast_io.cpp, and Codeforces' 64-bit compilers judge strict C++20
    if "$CXX" -std=c++20 -Wall -Wextra -Werror -fsyntax-only code_library/misc/fast_io.cpp 2> /dev/null; then
        echo "c++20: fast_io.cpp builds as strict C++20"
        return
    fi
    echo "c++20: fast_io.cpp does not build as strict C++20"
    failed=$((failed + 1))
    failures+=("code_library/misc/fast_io.cpp (not C++20)")
}

check_headers(){  # every template opens with a header that states its complexity
    local file bad=()
    while IFS= read -r file; do
        if [[ "$file" == *.py ]]; then
            python3 -c 'import ast, sys; doc = ast.get_docstring(ast.parse(open(sys.argv[1]).read())) or ""; sys.exit("Complexity" not in doc)' "$file" || bad+=("$file")
        else
            awk 'NR == 1 && !/^\/\*\*\*/ {exit 1} /^\*\*\*\// {exit !found} /^ \* Complexity/ {found = 1} END {if (!found) exit 1}' "$file" || bad+=("$file")
        fi
    done < <(git ls-files -co --exclude-standard 'code_library/*.cpp' 'code_library/*.py')

    echo "headers: ${#bad[@]} templates without a header stating their complexity"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (no complexity in header)}")
}

check_complexity_notation(){  # products inside O(...) are written with a space, O(n m), never O(n * m)
    local bad=()
    # The recursive group matches nested parentheses, so O(sqrt(n) * m) is caught too
    mapfile -t bad < <(git grep --untracked -noP '\bO(\((?:[^()]|(?1))*\))' -- 'code_library/*.cpp' 'code_library/*.py' \
        'code_library/*.md' README.md | grep -F '*')

    echo "complexity notation: ${#bad[@]} O(...) products written with *"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (product with *)}")
}

check_copies(){  # a "/// BEGIN COPY <name> from <file>" region must match "/// BEGIN SHARED <name>" in <file> byte for byte
    local file name src copy orig total=0 bad=()
    while IFS= read -r file; do
        while IFS='|' read -r name src; do
            total=$((total + 1))
            copy="$(awk -v n="$name" '$0 ~ "^ */// BEGIN COPY "n" from " {on = 1; next} $0 ~ "^ */// END COPY "n"$" {on = 0} on' "$file")"
            orig="$(awk -v n="$name" '$0 ~ "^ */// BEGIN SHARED "n"$" {on = 1; next} $0 ~ "^ */// END SHARED "n"$" {on = 0} on' "$src" 2> /dev/null)"
            [[ -n "$orig" && "$copy" == "$orig" ]] || bad+=("$file ($name from $src)")
        done < <(grep -oP '/// BEGIN COPY \K\S+ from \S+' "$file" | sed 's/ from /|/')
    done < <(git ls-files -co --exclude-standard 'code_library/*.cpp')

    echo "copies: ${#bad[@]} of $total copied regions differ from their original"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  drifted: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (drifted copy)}")
}

check_whitespace(){  # tabs, trailing whitespace, CRLF or a missing final newline
    local file bad=()
    while IFS= read -r file; do
        if grep -qP '\t|[ \t]$|\r' "$file" || [[ -s "$file" && -n "$(tail -c1 "$file")" ]]; then
            bad+=("$file")
        fi
    done < <(git ls-files -co --exclude-standard '*.cpp' '*.h' '*.py' '*.md' '*.sh' '*.yml')

    echo "whitespace: ${#bad[@]} files with tabs, trailing whitespace, CRLF or no final newline"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (whitespace)}")
}

check_line_length(){  # a header or /// comment line is cut to 120 characters, never wrapped, Python headers too
    local bad=()
    mapfile -t bad < <({ git ls-files -co --exclude-standard 'code_library/*.cpp' 'stress_tests/*.cpp' 'stress_tests/*.h' 'judge_tests/*.cpp' | xargs awk '
        FNR == 1 {header = 0}
        /^\/\*\*\*/ {header = 1}
        (header || /\/\/\//) && length($0) > 120 {print FILENAME ":" FNR}
        /^\*\*\*\// {header = 0}'
        git ls-files -co --exclude-standard 'code_library/*.py' | xargs awk '
        FNR == 1 {doc = /^"""/}
        doc && length($0) > 120 {print FILENAME ":" FNR}
        FNR > 1 && /"""/ {doc = 0}'; })

    echo "line length: ${#bad[@]} header or comment lines over 120 characters"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (over 120 characters)}")
}

check_split_comments(){  # a comment is one /// line, so a sentence is never split over two
    local bad=()
    mapfile -t bad < <(git ls-files -co --exclude-standard 'code_library/*.cpp' 'stress_tests/*.cpp' 'stress_tests/*.h' 'judge_tests/*.cpp' | xargs awk '
        FNR == 1 {prev = 0}
        /^[ \t]*\/\/\/ (BEGIN|END) (COPY|SHARED) / {prev = 0; next}
        /^[ \t]*\/\/\// {if (prev) print FILENAME ":" FNR; prev = 1; next}
        {prev = 0}')

    echo "split comments: ${#bad[@]} /// lines continuing the comment above them"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (split comment)}")
}

check_style(){  # ){, ) const{, else{ and struct X{ open a body, ) {} is empty, keywords take a space, template arguments do not
    local line bad=()
    while IFS= read -r line; do
        contains "${line%%:*}" "${STYLE_SKIP[@]}" || bad+=("$line")
    done < <(git ls-files -co --exclude-standard '*.cpp' '*.h' | xargs grep -nP '\)( (const|noexcept|mutable|override|final))* \{(?!\})|\belse \{(?!\})|\b(struct|class|namespace|enum)\s+\w+(\s*:\s*[^{;]+)? \{(?!\})|\)\{\}|\b(for|if|while|switch)\(|\b(?!template\b|include\b)\w+ <(?=[\w:]+[\s\w:,<>*&]*>)')

    echo "style: ${#bad[@]} lines off the brace or spacing convention"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (style)}")
}

check_return_blank(){  # a return right after a } at its own indent is a new step, so a blank line separates them
    local line bad=()
    while IFS= read -r line; do
        contains "${line%%:*}" "${STYLE_SKIP[@]}" || bad+=("$line")
    done < <(git ls-files -co --exclude-standard '*.cpp' '*.h' | xargs awk '
        FNR == 1 {prev = ""}
        /^[ \t]*return[ ;(]/ {match($0, /^[ \t]*/); if (prev == substr($0, 1, RLENGTH) "}") print FILENAME ":" FNR}
        {prev = $0}')

    echo "return blank: ${#bad[@]} returns right after a closing brace without a blank line"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (return blank)}")
}

check_api_order(){  # the code defines a template's public calls in the order its header lists them
    local out bad=()
    out="$(git ls-files -co --exclude-standard 'code_library/*.cpp' | xargs python3 .github/scripts/api_order.py)" || script_crashed "api_order.py"
    [[ -n "$out" ]] && mapfile -t bad <<< "$out"

    echo "api order: ${#bad[@]} templates defining header calls out of header order"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (api order)}")
}

check_member_order(){  # a struct declares its types, constants and fields before its first method
    local out bad=()
    out="$(git ls-files -co --exclude-standard 'code_library/*.cpp' | xargs python3 .github/scripts/member_order.py)" || script_crashed "member_order.py"
    [[ -n "$out" ]] && mapfile -t bad <<< "$out"

    echo "member order: ${#bad[@]} struct fields or types declared after a method"
    [[ ${#bad[@]} -eq 0 ]] && return
    printf '  bad: %s\n' "${bad[@]}"
    failed=$((failed + ${#bad[@]}))
    failures+=("${bad[@]/%/ (member order)}")
}

changed_files(){  # files changed since CHANGED_SINCE in the working tree, new untracked files included
    git diff --name-only "$CHANGED_SINCE"
    git ls-files --others --exclude-standard
}

select_tests(){  # prints the tests to run, one per line
    local all changed file lib stress deps
    all="$(find "$TESTS_DIR" -type f \( -name '*.cpp' -o -name '*.py' \) ! -name 'stress.py' | sort)"
    if [[ -z "${CHANGED_SINCE:-}" ]] || ! git cat-file -e "${CHANGED_SINCE}^{commit}" 2> /dev/null; then
        [[ -n "${CHANGED_SINCE:-}" ]] && echo "CHANGED_SINCE=$CHANGED_SINCE is not a known commit, running everything" >&2
        echo "$all"
        return
    fi

    changed="$(changed_files)"
    for file in "${SHARED[@]}"; do
        grep -qxF "$file" <<< "$changed" && { echo "$file changed, running everything" >&2; echo "$all"; return; }
    done

    while IFS= read -r file; do
        [[ -z "$file" ]] && continue
        lib="code_library/${file#*/}" stress="stress_tests/${file#*/}"
        deps="$lib"$'\n'"$stress"
        # A stress test may build on other library files, e.g. the hld test runs against segment_tree.cpp
        [[ "$TESTS_DIR" == "stress_tests" && -f "$stress" ]] && deps+=$'\n'"$(grep -oP '#include "(\.\./)+\Kcode_library/[^"]+' "$stress")"
        if grep -qxFf <(grep . <<< "$deps") <<< "$changed"; then echo "$file"; fi
    done <<< "$all"
}

if [[ -n "${RUN_TESTS_WORKER:-}" ]]; then  # one test, run by the parallel driver below
    cd "$ROOT" || exit 1
    run_one "$2"
    exit 0
fi

echo "$("$CXX" --version | head -1) | $("$PYTHON" --version) | build: $BUILD_MODE | jobs: $JOBS"

cd "$ROOT" || exit 1
TESTS_DIR="code_library"
[[ "$MODE" == "stress" ]] && TESTS_DIR="stress_tests"

: > "$BUILD_DIR/results"
tests="$(select_tests)"
echo "running $(grep -c . <<< "$tests") of $(find "$TESTS_DIR" -type f \( -name '*.cpp' -o -name '*.py' \) ! -name 'stress.py' | wc -l) tests"
grep . <<< "$tests" | RUN_TESTS_WORKER=1 xargs -P "$JOBS" -I{} bash "$0" "$MODE" {}

passed=$(grep -c '^OK' "$BUILD_DIR/results")
skipped=$(grep -c '^SKIP' "$BUILD_DIR/results")
failed=$(grep -c '^FAIL' "$BUILD_DIR/results")
failures=()
while IFS=$'\t' read -r _ file reason; do failures+=("$file ($reason)"); done < <(grep '^FAIL' "$BUILD_DIR/results")
selected=$(grep -c . <<< "$tests")
if [[ $((passed + skipped + failed)) -ne $selected ]]; then  # a worker died without reporting, never pass silently
    failures+=("$((selected - passed - skipped - failed)) of $selected selected tests reported no result")
    failed=$((failed + 1))
fi

echo
[[ "$MODE" == "stress" ]] && check_coverage
check_readme
check_index_descriptions
check_judge_marks
check_practice
check_practice_copies
check_practice_titles
check_practice_toc
check_order
[[ "$MODE" == "self" ]] && check_old_judges
[[ "$MODE" == "self" ]] && check_cpp20
check_headers
check_complexity_notation
check_copies
check_whitespace
check_line_length
check_split_comments
check_style
check_return_blank
check_member_order
check_api_order
echo "passed: $passed  failed: $failed  skipped: $skipped"
if [[ $failed -gt 0 ]]; then
    printf '  failed: %s\n' "${failures[@]}"
    exit 1
fi
