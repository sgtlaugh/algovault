"""member_order.py <files>: prints file:line for each struct field or type declared after the struct's first method

Nested and indented structs are checked too. A method is a member line with a parameter list that opens a body,
on its own line or as a one-line body like int f(){ return 1; }. A type is any struct, union, enum, using or typedef,
on one line or opening a multi-line body.
"""
import re
import sys

STRUCT = re.compile(r'^( *)struct \w+( : [^{]+)?\{$')
METHOD = re.compile(r'^[^(=]*\(.*\{(.*\})?$')
TYPE = re.compile(r'(struct|union|enum|using|typedef)\b')
TEMPLATE_ARGS = re.compile(r'<[^<>]*>')


def is_field(body):
    """A declaration ending in ';' whose name has no parameter list, so function<int(int)> f; and int a = f(3); count."""
    if not body.endswith(';') or re.match(r'(return|friend) ', body) or 'operator' in body:
        return False
    declarator = body.split('=')[0]
    while TEMPLATE_ARGS.search(declarator):
        declarator = TEMPLATE_ARGS.sub('', declarator)
    return '(' not in declarator


def check(path):
    stack = []  # [indent of the struct's members, seen a method]
    for number, line in enumerate(open(path, encoding='utf-8'), 1):
        line = line.rstrip('\n')
        indent = len(line) - len(line.lstrip(' '))
        while stack and line.strip() and indent < stack[-1][0]:
            stack.pop()
        if stack and indent == stack[-1][0] and line[indent] not in '/}':
            body = line[indent:]
            if TYPE.match(body):
                if stack[-1][1]:
                    print(f'{path}:{number}')
            elif METHOD.match(body):
                stack[-1][1] = True
            elif stack[-1][1] and is_field(body):
                print(f'{path}:{number}')
        match = STRUCT.match(line)
        if match:
            stack.append([len(match.group(1)) + 4, False])


for path in sys.argv[1:]:
    check(path)
