#!/bin/bash
# check_solution.sh [--size-limit <bytes>] <solution> <template> [<template> ...]
# Checks a practice solution before it is submitted: the template copies come first and unchanged (POJ, UVa and HDU may adapt
# them for C++11, SPOJ for C++14), fast_io.cpp is copied last, the code after them has no comments, no stdio or iostream and no warnings,
# and the file builds for its judge
# --size-limit: the judge's source limit; fast_io may then be left out, with scanf and printf, only when its copy cannot fit
# A .py solution gets only the copy, comment and py_compile checks
set -uo pipefail
size_limit=0
[[ "${1:-}" == "--size-limit" ]] && { size_limit=$2; shift 2; }
solution=$1; shift
bad=0
cxx="${CXX:-g++}"

# A Python template's copy ends before its def main() or its if __name__ block, and fio and g++ do not apply
if [[ "$solution" == *.py ]]; then
    copy_lines=0
    for template in "$@"; do
        n=$(awk '/^(def main\(\)|if __name__ ==)/{exit} {print}' "$template" | grep -c '')
        if ! cmp -s <(sed -n "$((copy_lines + 1)),$((copy_lines + n))p" "$solution") <(head -n "$n" "$template"); then
            echo "FAIL: template copy of $template differs from code_library"; bad=1
        fi
        copy_lines=$((copy_lines + n))
    done
    mkdir -p /tmp/verdict
    # Compile warnings fail, like an invalid escape: a DeprecationWarning in 3.11, a SyntaxWarning from 3.12
    out=$(python3 -I - "$solution" "$copy_lines" "/tmp/verdict/$(basename "$solution").pyc" 2>&1 <<'PY'
import io, py_compile, sys, tokenize, warnings
path, start, cfile = sys.argv[1], int(sys.argv[2]), sys.argv[3]
warnings.simplefilter('error')
try:
    py_compile.compile(path, cfile=cfile, doraise=True)
except py_compile.PyCompileError as e:
    sys.exit(f'FAIL: does not compile: {e.msg.strip()}')
with open(path, 'rb') as f:
    source = f.read()
for tok in tokenize.tokenize(io.BytesIO(source).readline):
    if tok.type == tokenize.COMMENT and tok.start[0] > start:
        print(f'FAIL: comment after the template copy, line {tok.start[0]}: {tok.string}')
PY
)
    [[ -n "$out" ]] && { echo "$out"; bad=1; }
    [[ $bad -eq 0 ]] && echo "OK: compiles with $(python3 --version), run it as python3 $solution"
    exit $bad
fi

# The trailing x keeps each copy's closing blank line, which command substitution would strip and so misjoin two copies
prefix=""
for template in "$@"; do
    part=$(awk '/^int main\(\)\{/{exit} {print}' "$template"; printf x)
    prefix+="${part%x}"
done
copy_lines=$(printf '%s' "$prefix" | grep -c '')
old_judge=0 std=c++17
[[ "$(basename "$solution")" =~ ^(poj|uva|hdu)_ ]] && old_judge=1 std=c++11
[[ "$(basename "$solution")" =~ ^spoj_ ]] && old_judge=1 std=c++14

if ! cmp -s <(head -n "$copy_lines" "$solution") <(printf '%s' "$prefix"); then
    changed=$(diff <(printf '%s' "$prefix") <(head -n "$copy_lines" "$solution") | grep -c '^[<>]')
    if [[ $old_judge -eq 1 ]]; then
        echo "note: template copy differs in $changed lines, allowed only where ${std^^} needs it"
    else
        echo "FAIL: template copy differs from code_library in $changed lines"
        bad=1
    fi
fi

comments=$(awk -v n="$copy_lines" 'NR > n && /\/\/|\/\*/ {print NR": "$0}' "$solution")
[[ -n "$comments" ]] && { echo "FAIL: comments after the template copy:"; echo "$comments"; bad=1; }

# All input and output go through fio: scanf, printf, cin or cout next to its buffers would reorder the stream
if [[ " $* " == *"misc/fast_io.cpp "* ]]; then
    stdio=$(grep -nP '\b(scanf|printf|puts|gets|getchar|putchar|cin|cout)\b' "$solution" | awk -F: -v n="$copy_lines" '$1 > n')
    [[ -n "$stdio" ]] && { echo "FAIL: stdio or iostream after the template copy, use fio read and write:"; echo "$stdio"; bad=1; }
elif [[ $size_limit -gt 0 ]]; then
    # Leaving fio out is allowed only when the judge's source limit forces it, and the solution itself must fit
    fio_bytes=$(awk '/^int main\(\)\{/{exit} {print}' code_library/misc/fast_io.cpp | wc -c)
    with_fio=$(( $(printf '%s' "$prefix" | wc -c) + fio_bytes ))
    size=$(wc -c < "$solution")
    [[ $with_fio -gt $size_limit ]] || { echo "FAIL: the copies with fast_io are $with_fio bytes, within the $size_limit limit, so copy fast_io"; bad=1; }
    [[ $size -le $size_limit ]] || { echo "FAIL: the solution is $size bytes, over the $size_limit byte limit"; bad=1; }
    [[ $bad -eq 0 ]] && echo "note: fast_io left out, the copies with it are $with_fio bytes against the $size_limit byte limit"
else
    echo "FAIL: copy code_library/misc/fast_io.cpp last, after the other templates"; bad=1
fi

# Layout rules from STYLE.md that a script can check without judgment; the solution part starts after the copies
layout=$(python3 -I - "$solution" "$copy_lines" "$old_judge" <<'PY'
import re, sys
path, start, old_judge = sys.argv[1], int(sys.argv[2]), sys.argv[3] == '1'
lines = open(path).read().split('\n')
# A declaration is "type name ..." ending in ';': class and template types and constructor arguments included, while
# assignments, calls and keyword statements like "return x;" are statements
decl_re = re.compile(r'^    (?:(?:const|static|unsigned|signed|long|short)\s+)*[A-Za-z_][\w:]*(?:<.*>)?[*&]*\s+[*&]*[A-Za-z_]\w*\s*(?:[=({\[,].*)?;$')
keywords = ('return', 'delete', 'throw', 'goto', 'else', 'case', 'using', 'typedef', 'break', 'continue', 'do')


class Decl:
    @staticmethod
    def match(line):
        return decl_re.match(line) and line.split()[0] not in keywords


decl = Decl()
fail, note = [], []

for i in range(start, len(lines)):
    no, line = i + 1, lines[i]
    if line == '' and i > start and lines[i - 1] == '':
        fail.append(f'{no}: two blank lines in a row')
    m = re.match(r'#define (\w+)\(', line)
    if m and m.group(1) not in ('clr', 'dbg'):
        fail.append(f'{no}: macro {m.group(1)}() takes arguments, write a function')
    m = re.match(r'^([ \t]*)return[ ;(]', line)
    if m and i > start and lines[i - 1] == m.group(1) + '}':
        fail.append(f'{no}: no blank line before a return right after a closing brace')
    if re.search(r"(\b[a-z_]\w*(\[[^]]*\])?\s*[-+]\s*|[<>]=?\s*)(48|57|65|90|97|122)\b", line):
        note.append(f'{no}: an ASCII code where a character literal would read better: {line.strip()}')

    if re.match(r'^\S.*\)\{$', line) and not line.startswith(('struct', 'namespace')):
        end = i + 1
        while end < len(lines) and lines[end] != '}':
            end += 1
        is_main = line.startswith('int main')
        # A short helper (one declaration, one loop, the return) needs no blank line after its declarations
        if not is_main and end - i - 1 < 8:
            continue
        j = i + 1
        while j < end and decl.match(lines[j]):
            j += 1
        if j > i + 1 and lines[j] != '':
            fail.append(f'{j + 1}: no blank line after the declarations at the top of the function')

if old_judge:
    text = '\n'.join(lines[start:])
    if re.search(r'\bread\(t\);', text) and not re.search(r'while \(read\(', text):
        note.append('the test count is read once, UVa, POJ and HDU files often repeat the block: while (read(t)){ while (t--){')

for f in fail:
    print('FAIL ' + f)
for n in note:
    print('note ' + n)
PY
)
if [[ -n "$layout" ]]; then
    grep '^FAIL' <<< "$layout" | sed 's/^FAIL /FAIL: layout, line /' && bad=1
    grep '^note' <<< "$layout" | sed 's/^note /note: /'
fi

warnings=$("$cxx" -std=c++17 -Wall -Wextra -fsyntax-only "$solution" 2>&1 | grep -P "^\Q$solution\E:\d+:\d+: warning" |
    awk -F: -v n="$copy_lines" '$2 > n')
[[ -n "$warnings" ]] && { echo "FAIL: warnings after the template copy:"; echo "$warnings"; bad=1; }

if [[ $std == c++11 ]]; then
    # GCC 5 in C++11 mode on the judge; -O0 linking catches static constexpr members used without a definition
    # -Wpedantic makes GCC flag C++17 features like namespace a::b, and only the -extensions groups become errors
    flags=(-std=c++11 -Wpedantic -Werror=c++14-extensions -Werror=c++17-extensions -O0)
elif [[ $std == c++14 ]]; then
    # SPOJ's GCC only warns on structured bindings in C++14, so only errors fail here
    flags=(-std=c++14 -O0)
else
    flags=(-std=c++17 -O2)
fi
# One binary per solution name, so parallel checks of different problems never overwrite each other
bin=/tmp/verdict/$(basename "$solution" .cpp)
mkdir -p /tmp/verdict
# GCC 16's bits/stdc++.h no longer includes <cassert>, and this flag drops it from older GCC's too
flags+=(-D_GLIBCXX_NO_ASSERT)
out=$("$cxx" "${flags[@]}" "$solution" -o "$bin" 2>&1) || { echo "FAIL: does not build with ${flags[*]}:"; grep -m5 -E 'error|undefined' <<< "$out"; bad=1; }
# The -O0 build only proves linking: the binary that gets timed is rebuilt at -O2, an -O0 one runs about 10x slower
if [[ $old_judge -eq 1 && $bad -eq 0 ]]; then
    flags=(-std=$std -O2 -D_GLIBCXX_NO_ASSERT)
    out=$("$cxx" "${flags[@]}" "$solution" -o "$bin" 2>&1) || { echo "FAIL: does not build with ${flags[*]}:"; grep -m5 -E 'error|undefined' <<< "$out"; bad=1; }
fi

# GCC 14 flags miss GCC 5 library differences, like tuple's explicit constructor or glibc's minor() macro
if [[ $std == c++11 ]] && docker image inspect gcc:5 > /dev/null 2>&1; then
    dir="$(cd "$(dirname "$solution")" && pwd)"
    out=$(docker run --rm -v "$dir":/src:ro gcc:5 g++ -std=c++11 -O0 "/src/$(basename "$solution")" -o /dev/null 2>&1) ||
        { echo "FAIL: does not build on GCC 5:"; grep -m5 -E 'error|undefined' <<< "$out"; bad=1; }
elif [[ $std == c++11 ]]; then
    echo "note: docker pull gcc:5 checks against the judge's real compiler"
fi

[[ $bad -eq 0 ]] && echo "OK: built as $bin with ${flags[*]}"
exit $bad
