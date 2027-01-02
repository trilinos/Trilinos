#!/usr/bin/env python3
# Lists the deprecated and removed keywords of krino's input, oldest first, from its input reference:
#   krino --input_reference yaml > reference.yaml
#   python3 list_retired_input_keywords.py reference.yaml
# Each line: the date it was retired, deprecated or removed, its path, and its replacement.  The parser code still
# reading a deprecated keyword is tagged "DEPRECATED <date>" (grep -rn "DEPRECATED 20" krino/krino).
import sys
import yaml


def retired_keywords(entries, path):
    if not isinstance(entries, dict):
        return
    for name, entry in entries.items():
        if not isinstance(entry, dict):
            continue
        keywordPath = path + '/' + name if path else name
        for field in ('deprecated', 'removed'):
            if field in entry:
                yield str(entry[field]), field, keywordPath, entry.get('replaced_by', '')
        yield from retired_keywords(entry.get('keywords'), keywordPath)
        for nested in [entry.get('items')] + list(entry.get('forms') or []):
            if isinstance(nested, dict):
                yield from retired_keywords(nested.get('keywords'), keywordPath)
                for form in nested.get('forms') or []:
                    if isinstance(form, dict):
                        yield from retired_keywords(form.get('keywords'), keywordPath)


if __name__ == '__main__':
    with open(sys.argv[1]) as referenceFile:
        reference = yaml.safe_load(referenceFile)
    for date, field, path, replacement in sorted(set(retired_keywords(reference, ''))):
        print(f'{date}  {field:10}  {path}' + (f'  -> {replacement}' if replacement else ''))
