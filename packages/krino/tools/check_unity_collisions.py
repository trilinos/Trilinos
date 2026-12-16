#!/usr/bin/env python3
# Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
# Solutions of Sandia, LLC (NTESS). Under the terms of Contract
# DE-NA0003525 with NTESS, the U.S. Government retains certain rights
# in this software.
#
# Use of this source code is governed by a BSD-style
# license that can be found in the LICENSE file.
"""Finds names that collide when the .cpp files of a directory are compiled together, as unity builds do.

File-local names (in an unnamed namespace, or static functions) are private to a file, but a unity build puts the files
of a directory into one translation unit, so two files defining the same file-local name fail to compile there, though
every other build accepts them.  This lists, for each directory:
  - functions in an unnamed namespace, or static, defined in two files with the same name and parameter types;
  - types, aliases and variables in an unnamed namespace defined in two files with the same name.

Usage:
  check_unity_collisions.py [--ref GIT_REF] [DIR ...]
With --ref, the files are read from that commit (default: the working tree).  The default directories are every
directory under krino/ with two or more .cpp files.  Exits 1 if it finds a collision.
"""

import argparse
import collections
import os
import re
import subprocess
import sys

CONTROL_WORDS = {'if', 'for', 'while', 'switch', 'catch', 'return', 'sizeof', 'decltype', 'alignof', 'static_assert'}


def strip_comments_strings_and_preprocessor(text):
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if text.startswith('//', i):
            j = text.find('\n', i)
            i = n if j < 0 else j
        elif text.startswith('/*', i):
            j = text.find('*/', i + 2)
            i = n if j < 0 else j + 2
            out.append(' ')
        elif c == 'R' and text.startswith('R"', i):
            m = re.match(r'R"([^(\s]*)\(', text[i:])
            if m:
                end = text.find(')' + m.group(1) + '"', i)
                i = n if end < 0 else end + len(m.group(1)) + 2
                out.append('""')
            else:
                out.append(c)
                i += 1
        elif c in '"\'':
            j = i + 1
            while j < n and text[j] != c:
                j += 2 if text[j] == '\\' else 1
            out.append(c + c)
            i = j + 1
        elif c == '#' and (i == 0 or text[i - 1] == '\n' or text[:i].rstrip(' \t').endswith('\n')):
            # A preprocessor line, with its continuations.
            while i < n and text[i] != '\n':
                i += 2 if text[i] == '\\' else 1
        else:
            out.append(c)
            i += 1
    return ''.join(out)


def split_top_level(text, sep):
    parts, depth, start = [], 0, 0
    for i, c in enumerate(text):
        if c in '<([{':
            depth += 1
        elif c in '>)]}':
            depth -= 1
        elif c == sep and depth == 0:
            parts.append(text[start:i])
            start = i + 1
    parts.append(text[start:])
    return parts


def parameter_types(params):
    """The parameter types, without names and default values."""
    types = []
    for param in split_top_level(params, ','):
        param = split_top_level(param, '=')[0].strip()
        if not param or param == 'void':
            continue
        tokens = re.findall(r'::|[A-Za-z_]\w*|\S', param)
        if len(tokens) >= 2 and re.match(r'[A-Za-z_]\w*$', tokens[-1]) and tokens[-2] != '::' and \
                tokens[-1] not in ('const', 'int', 'double', 'float', 'char', 'bool', 'unsigned', 'long', 'short',
                                   'size_t', 'auto'):
            tokens = tokens[:-1]
        types.append(' '.join(tokens))
    return ', '.join(types)


def file_local_names(text):
    """The file-local functions (name, parameter types) and other names (types, aliases, variables) of a file."""
    text = strip_comments_strings_and_preprocessor(text)
    functions, others = set(), set()
    # The kind of each open brace: 'anon', 'namespace', or 'other' (types, functions, initializers).
    stack = []
    statement = []

    def in_namespace_scope():
        return all(kind in ('anon', 'namespace') for kind in stack)

    def in_unnamed_namespace():
        return in_namespace_scope() and 'anon' in stack

    def record_declaration(decl, isDefinitionBody):
        decl = ' '.join(decl.split())
        if not decl or not in_namespace_scope():
            return
        decl = re.sub(r'^template\s*<.*?>\s*(?=\w)', '', decl)
        m = re.match(r'^(?:struct|class|union|enum(?:\s+class|\s+struct)?)\s+([A-Za-z_]\w*)\b', decl)
        if m and in_unnamed_namespace():
            others.add(('type', m.group(1)))
            return
        m = re.match(r'^using\s+([A-Za-z_]\w*)\s*=', decl)
        if m and in_unnamed_namespace():
            others.add(('alias', m.group(1)))
            return
        m = re.match(r'^(.*?)\b([A-Za-z_]\w*)\s*\((.*)\)\s*(?:const\s*)?(?:noexcept\s*)?(?:->\s*[^{]*)?$', decl)
        if m and isDefinitionBody and m.group(2) not in CONTROL_WORDS:
            isStatic = re.match(r'^(?:\[\[[^\]]*\]\]\s*)?(?:inline\s+|constexpr\s+)*static\b', decl) is not None
            prefix = m.group(1).strip()
            if prefix and not prefix.endswith('::') and '::' not in prefix.split()[-1:] and \
                    (in_unnamed_namespace() or isStatic):
                functions.add((m.group(2), parameter_types(m.group(3))))
            return
        if in_unnamed_namespace() and not isDefinitionBody:
            m = re.match(r'^(?:static\s+)?(?:inline\s+)?(?:constexpr|const)\b.*?\b([A-Za-z_]\w*)\s*(?:=|\{|$|\[)', decl)
            if m and '(' not in decl.split('=')[0]:
                others.add(('variable', m.group(1)))

    for c in text:
        if c == '{':
            decl = ''.join(statement).strip()
            if re.match(r'^namespace\s*$', decl) or re.match(r'^inline\s+namespace\s*$', decl):
                stack.append('anon')
            elif re.match(r'^(?:inline\s+)?namespace\s+[\w:]+\s*$', decl):
                stack.append('namespace')
            elif re.match(r'^extern\s*""\s*$', decl):
                stack.append('namespace')
            else:
                record_declaration(decl, isDefinitionBody=True)
                stack.append('other')
            statement = []
        elif c == '}':
            if stack:
                stack.pop()
            statement = []
        elif c == ';':
            record_declaration(''.join(statement), isDefinitionBody=False)
            statement = []
        else:
            statement.append(c)
    return functions, others


def read_file(path, ref):
    if ref is None:
        with open(path, encoding='utf-8', errors='replace') as f:
            return f.read()
    return subprocess.run(['git', 'show', f'{ref}:{path}'], capture_output=True, text=True, check=True).stdout


def list_cpp_files(dirs, ref, root):
    if ref is None:
        files = []
        for d in dirs or [root]:
            for dirpath, _, names in os.walk(d):
                files += [os.path.join(dirpath, n) for n in names if n.endswith('.cpp')]
        return files
    out = subprocess.run(['git', 'ls-tree', '-r', '--name-only', ref] + (dirs or [root]),
                         capture_output=True, text=True, check=True).stdout.split()
    return [f for f in out if f.endswith('.cpp')]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--ref', help='read the files from this git commit instead of the working tree')
    parser.add_argument('dirs', nargs='*', help='directories to check (default: all of krino/)')
    args = parser.parse_args()

    files = list_cpp_files(args.dirs, args.ref, 'krino')
    byDir = collections.defaultdict(list)
    for f in files:
        byDir[os.path.dirname(f)].append(f)

    numCollisions = 0
    for d in sorted(byDir):
        if len(byDir[d]) < 2:
            continue
        functionFiles = collections.defaultdict(list)
        otherFiles = collections.defaultdict(list)
        for f in sorted(byDir[d]):
            functions, others = file_local_names(read_file(f, args.ref))
            for key in functions:
                functionFiles[key].append(os.path.basename(f))
            for key in others:
                otherFiles[key].append(os.path.basename(f))
        for (name, params), fs in sorted(functionFiles.items()):
            if len(fs) > 1:
                numCollisions += 1
                print(f'{d}: function {name}({params}) in {", ".join(fs)}')
        for (kind, name), fs in sorted(otherFiles.items()):
            if len(fs) > 1:
                numCollisions += 1
                print(f'{d}: {kind} {name} in {", ".join(fs)}')
    if numCollisions:
        print(f'{numCollisions} collisions in unity builds.')
    return 1 if numCollisions else 0


if __name__ == '__main__':
    sys.exit(main())
