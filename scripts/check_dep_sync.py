import sys
from pathlib import Path

import tomlkit

path_a = Path('packages/go-continuum/pyproject.toml')
path_b = Path('packages/goco-helpers/pyproject.toml')

doc_a = tomlkit.parse(path_a.read_text(encoding='utf-8'))
doc_b = tomlkit.parse(path_b.read_text(encoding='utf-8'))

deps_a = doc_a.get('tool', {}).get('poetry', {}).get('dependencies', {})
deps_b = doc_b.get('tool', {}).get('poetry', {}).get('dependencies', {})

updated = []
for pkg in deps_a.keys() & deps_b.keys():
    if deps_a[pkg] != deps_b[pkg]:
        old_val = deps_b[pkg]
        deps_b[pkg] = deps_a[pkg]
        updated.append(f'  {pkg}: {old_val!r} -> {deps_a[pkg]!r}')

if updated:
    path_b.write_text(tomlkit.dumps(doc_b), encoding='utf-8')
    print('Synced shared dependencies from go-continuum to goco-helpers:')
    print('\n'.join(updated))
    print('\nStage updated packages/goco-helpers/pyproject.toml and re-commit.')
    sys.exit(1)
