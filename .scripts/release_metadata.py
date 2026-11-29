#!/usr/bin/env python3
"""Small release input/provenance checks; never creates tags or publishes."""
import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path


def command(*args, cwd=None):
    return subprocess.check_output(args, cwd=cwd, text=True).strip()


def package(root):
    return tomllib.loads((root / 'Cargo.toml').read_text())['package']


def inputs(root):
    data = json.loads((root / 'release-dependencies.json').read_text())
    if data.get('schema') != 1 or data.get('package') != package(root)['name']:
        raise ValueError('release input schema/package mismatch')
    if not isinstance(data.get('siblings'), dict):
        raise ValueError('siblings must be an object')
    cargo = tomllib.loads((root / 'Cargo.toml').read_text())
    required = {name for section in ('dependencies', 'dev-dependencies')
                for name, entry in cargo.get(section, {}).items()
                if isinstance(entry, dict) and entry.get('path', '').startswith('../')}
    # The current mode consumer also needs argloc's sibling path at load time.
    if 'lamina-mode' in required:
        required.add('argloc')
    if set(data['siblings']) != required:
        raise ValueError('pinned siblings differ from the required family layout')
    for name, entry in data['siblings'].items():
        if not re.fullmatch(r'(lamina-[a-z]+|argloc)', name):
            raise ValueError('invalid sibling name')
        if not re.fullmatch(r'[0-9a-f]{40}', entry['ref']):
            raise ValueError('sibling ref must be a full commit SHA')
        if not re.fullmatch(r'[0-9]+\.[0-9]+\.[0-9]+(?:[.-][0-9A-Za-z.-]+)?', entry['version']):
            raise ValueError('invalid sibling version')
    return data


def verify(root, data):
    result = {}
    for name, expected in data['siblings'].items():
        sibling = root.parent / name
        actual = command('git', 'rev-parse', 'HEAD', cwd=sibling)
        meta = package(sibling)
        if actual != expected['ref'] or meta['name'] != name or meta['version'] != expected['version']:
            raise ValueError(f'{name}: pinned source/version mismatch')
        if command('git', 'status', '--porcelain', cwd=sibling):
            raise ValueError(f'{name}: dirty pinned source')
        result[name] = {'commit': actual, 'version': meta['version']}
    return result


def check_tag(root, channel, tag):
    version = package(root)['version']
    if channel == 'python':
        python_root = root / 'lamina-py'
        py = tomllib.loads((python_root / 'pyproject.toml').read_text())['project']['version']
        native = package(python_root)['version']
        if py != native or py != version:
            raise ValueError('mode, Python Cargo and pyproject versions must agree')
        expected = 'lamina-py-v' + py
    else:
        expected = 'v' + version
    if tag != expected:
        raise ValueError(f'tag {tag!r} does not match {expected!r}')


def registry_graph(metadata):
    root_id = metadata['resolve']['root']
    for item in metadata['packages']:
        if item['id'] != root_id and not str(item.get('source', '')).startswith('registry+'):
            raise ValueError(f'non-registry archive dependency: {item["name"]}')


def record(root, data, output, artifacts):
    sources = verify(root, data)
    sources[data['package']] = {'commit': command('git', 'rev-parse', 'HEAD', cwd=root),
                                'tree': command('git', 'rev-parse', 'HEAD^{tree}', cwd=root),
                                'version': package(root)['version']}
    output.mkdir(parents=True, exist_ok=True)
    shutil.copy2(root / 'release-dependencies.json', output / 'release-dependencies.json')
    locks = {}
    for name in sources:
        lock = root.parent / name / 'Cargo.lock'
        if lock.exists():
            shutil.copy2(lock, output / (name + '-Cargo.lock'))
            locks[name] = hashlib.sha256(lock.read_bytes()).hexdigest()
    hashes = {}
    if artifacts and artifacts.exists():
        for f in sorted(artifacts.glob('*')):
            if f.is_file() and f.suffix in {'.crate', '.whl'}:
                hashes[f.name] = hashlib.sha256(f.read_bytes()).hexdigest()
    evidence = {'schema': 1, 'sources': sources, 'lock_sha256': locks,
                'artifact_sha256': hashes, 'rustc': command('rustc', '--version'),
                'cargo': command('cargo', '--version'), 'host': platform.platform(),
                'workflow_run': os.environ.get('GITHUB_RUN_ID'),
                'scientific_evidence': data.get('scientific_evidence', []),
                'support': 'This run/target only; support requires the executed matrix.'}
    (output / 'provenance.json').write_text(json.dumps(evidence, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('operation', choices=['outputs', 'verify', 'tag', 'record', 'registry'])
    parser.add_argument('--root', type=Path, default=Path.cwd())
    parser.add_argument('--channel', choices=['rust', 'python'], default='rust')
    parser.add_argument('--tag')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--artifacts', type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    if args.operation == 'tag':
        check_tag(root, args.channel, args.tag)
        return
    if args.operation == 'registry':
        registry_graph(json.load(sys.stdin))
        return
    data = inputs(root)
    if args.operation == 'outputs':
        text = ''.join(f'{name.replace("-", "_")}={entry["ref"]}\n' for name, entry in data['siblings'].items())
        with open(os.environ['GITHUB_OUTPUT'], 'a') as stream:
            stream.write(text)
    elif args.operation == 'verify':
        print(json.dumps(verify(root, data), indent=2))
    else:
        if args.output is None:
            raise ValueError('--output is required')
        record(root, data, args.output, args.artifacts)


if __name__ == '__main__':
    main()
