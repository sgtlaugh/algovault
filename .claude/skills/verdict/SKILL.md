---
name: verdict
description: >
  Solve an algovault practice problem on its template in the user's own contest style, check it, hand it over for
  submission, and once the user reports it accepted, commit it under practice/ with the ✓ link. POJ, UVa and HDU
  solutions get a C++11 copy of the template, SPOJ ones a C++14 copy.
trigger: /verdict
allowed-tools: Read, Write, Edit, Glob, Grep, WebFetch, Bash(git grep:*), Bash(git diff:*), Bash(git log:*), Bash(git status:*), Bash(git show:*), Bash(ls:*), Bash(g++:*), Bash(python3:*), Bash(bash .claude/skills/verdict/scripts/check_solution.sh:*), Bash(bash .claude/skills/verdict/scripts/run_capped.sh:*), Bash(python3 .claude/skills/verdict/scripts/commit_one.py:*), Bash(env CHANGED_SINCE=:*), Bash(mkdir:*), Bash(cmp:*), Bash(diff:*), Bash(setsid:*), Bash(xclip:*), Bash(/tmp/verdict/:*)
argument-hint: "<problem URL or statement> [<topic>/<template file>] [--commit]"
---

# /verdict - an accepted practice solution in the user's style

Read `## Practice problems` in `CONTRIBUTING.md` and all of `STYLE.md` next to this file on every run. Scratch files go in `/tmp/verdict/`. Never look up the user's old solutions: solve the problem fresh.

## Steps

1. **Problem.** Fetch the statement and limits with `python3 .claude/skills/verdict/scripts/vjudge_statement.py <problem URL>`, which reads them through vjudge, since Codeforces and SPOJ block scripts; samples print verbatim between ``` fences. vjudge blocks scripted logins, so the script needs a browser session cookie and prints how to add one; never retry the login. When it fails, fetch the judge's page: Codeforces statements are in the Hugging Face dataset `open-r1/codeforces` or on the Wayback Machine, AOJ ones at `onlinejudge.u-aizu.ac.jp/api/resources/descriptions/en/<id>`. When that fails too, ask the user to paste the statement instead of guessing. Find its entry in `code_library/<topic>/README.md`: the `#### ` section header and the exact entry line. A problem missing from the README needs the user's approval before it is added.
2. **Template.** Copy the section's template from `code_library/` byte for byte up to its `int main(){`, never from `practice/`; a Python template up to its `def main():` or `if __name__`, without `fast_io`. A solution on two templates copies both, in the order they are used. Every solution then copies `code_library/misc/fast_io.cpp` the same way, last, unless the section's template is that file: all input and output go through `fio`, about 7x faster than `scanf` for integers and 3x for strings, and never slower. The one exception is a judge source limit too small for the `fio` copy: then leave it out, use `scanf` and `printf`, and pass the limit to the checker with `--size-limit <bytes>`, the `code_length_limit` the fetch printed, which fails unless the limit really forces it.
3. **C++11 for POJ, UVa and HDU, C++14 for SPOJ.** POJ, UVa and HDU compile C++11 with GCC 5, SPOJ at most C++14. Change the copy only where `check_solution.sh` reports an error, with the smallest fix from the table below, and keep every other line identical.
4. **Solve.** Correctness first, then speed: pick the algorithm that fits the limits with room, and use the template's API as its header documents it. Write everything after the copies to `STYLE.md`: no comments, the user's habits, blank lines between steps.
5. **Check:**
   ```bash
   bash .claude/skills/verdict/scripts/check_solution.sh <solution> <template> [<template> ...] code_library/misc/fast_io.cpp
   ```
   A Python solution passes its templates alone, without `fast_io.cpp`; the checker then checks the copies, comments and a `py_compile` build.
   It must print `OK`. Then run what its `OK` line names, the binary `/tmp/verdict/<solution name>` or `python3 <solution>`, and every brute force or generator through
   `bash .claude/skills/verdict/scripts/run_capped.sh <command>` (4 GiB, 120 s CPU each), on inputs you wrote, never on
   files picked up by name: a wrong input once made a solution allocate 26 GB and froze the machine:
   - every sample, compared with `diff` against the expected output, exactly
   - one random input at the maximum limits, timed, at most half the time limit
   - a brute force on small random inputs, compared with `diff`, unless `main` only reads the input, makes the template's calls and prints their results
6. **Hand over.** Copy the file to the clipboard, then confirm it in a separate call, since a plain `xclip` dies with its shell:
   ```bash
   setsid -f xclip -selection clipboard -i <solution> < /dev/null > /dev/null 2>&1
   xclip -selection clipboard -o | cmp - <solution>
   ```
   Wait for the user's verdict. Wrong answer or time limit: fix, check again and hand over again.
   On UVa, only when the user says submit, `python3 .claude/skills/verdict/scripts/uva_submit.py submit <code> <solution>` submits and waits
   for the verdict; credentials stay in `~/.config/uva/` (mode 600), several submissions run one at a time with a random 2-5 s pause.
   When uHunt is down the verdict does not arrive: read it with `uva_submit.py verdicts` and never resubmit blindly.
7. **Commit**, only after the user reports it accepted and said commit, or passed `--commit`. Save it as `practice/<topic>/<judge>_<code>.cpp` (naming per CONTRIBUTING, `_<template>` suffix when the problem has solutions on several templates), run `env CHANGED_SINCE=HEAD JOBS=4 bash .github/scripts/run_tests.sh self` until it exits 0, then:
   ```bash
   python3 .claude/skills/verdict/scripts/commit_one.py <readme> '<section header>' '<entry line>' <solution> '<message>'
   ```
   It stages only the solution and its README line, so another session's edits stay out, and if the commit fails it unstages both and restores the README, so a rerun with the same arguments works.
   A new entry the user approved goes in with `insert` as a 6th argument, in natural order. A problem listed under a second template the same solution uses gets its link there with `link` as a 6th argument, after the first commit. Message `feat: add <judge> <code> <title> on the <template>`, at most 72 characters, no body. No AI attribution, never `--no-verify`, never amend, never push.

## C++11 fixes for POJ, UVa and HDU, and C++14 fixes for SPOJ

SPOJ needs only the rows for C++17 features: `optional`, `gcd`, `clamp`, the `_v` traits, `if constexpr`, missing template arguments and inline variables.

| Error | Smallest fix |
|---|---|
| `structured bindings only available with -std=c++17` | `.first` / `.second`, or `tie(a, b) = f()`; a binding that writes back becomes a reference to the pair |
| `wrong number of template arguments`, `missing template arguments` | Spell them: `SegmentTree<int> st(a)` |
| `undefined reference to X::NAME` | Define it after the struct: `constexpr long long X::NAME;`, or `template <typename T> constexpr int X<T>::NAME;` |
| `inline variables are only available` | Drop `inline` and define it once after the struct as above |
| `optional does not name a type` | Delete the function when the solution never calls it, else return `pair<bool, T>` |
| `gcd` or `lcm` not declared | `__gcd(a, b)`, `a / __gcd(a, b) * b`, with `abs` on any argument that can be negative: `__gcd(-6, 4)` is -2 where `gcd` gives 2 |
| `is_same_v`, `void_t`, `if constexpr` | Keep only the branch the solution's types take, or `is_same<A, B>::value` |
| `make_unsigned_t`, `decay_t`, `enable_if_t` or another `_t` alias not declared | The C++11 spelling: `typename make_unsigned<T>::type`, likewise `typename decay<X>::type` |
| `auto` in a lambda parameter or as a return type | The real type; a lambda that recursed through an `auto&& self` parameter becomes a `function<...>` calling itself by name |
| `converting to tuple from initializer list would use explicit constructor` (GCC 5) | `make_tuple(...)` instead of `{...}`, only on that error: UVa accepts `push_back({u, v, w})` |
| `constexpr` function body not a single return, call to non-constexpr | Drop that `constexpr` unless a compile-time constant needs it |
| `clamp` not declared | `max(lo, min(x, hi))` |
| `could not convert {...}` for a struct with default member values | Add a constructor taking the fields |

## Output

The report MUST contain, in this order:

1. **Problem:** judge, code, title, and the README section and entry.
2. **Approach:** the algorithm in two or three plain sentences and why it fits the limits.
3. **C++11 or C++14 changes:** each changed line of the template copy with its table row, or "none".
4. **Checks:** the `check_solution.sh` line, each sample's result, and the max input's time.
5. **Status:** "in clipboard, waiting for the verdict", or the commit sha and subject.
