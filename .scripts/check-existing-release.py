#!/usr/bin/env python3
"""Fail closed on existing-version conflicts; never publish or authenticate."""
import hashlib
import json
import os
from pathlib import Path
import tomllib
import urllib.error
import urllib.request


def should_publish(archive, query):
    try:
        published = query()
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return True
        raise
    checksum = hashlib.sha256(archive.read_bytes()).hexdigest()
    if published['version']['checksum'] != checksum:
        raise ValueError('published version has a different archive; refusing promotion')
    return False


def main():
    package = tomllib.loads(Path('Cargo.toml').read_text())['package']
    name, version = package['name'], package['version']
    archive = Path('target/package') / f'{name}-{version}.crate'
    request = urllib.request.Request(
        f'https://crates.io/api/v1/crates/{name}/{version}',
        headers={'User-Agent': 'lamina-release-verification/1.0'},
    )

    def query():
        with urllib.request.urlopen(request, timeout=30) as response:
            return json.load(response)

    publish = should_publish(archive, query)
    with open(os.environ['GITHUB_OUTPUT'], 'a') as output:
        output.write(f'publish={str(publish).lower()}\n')
    print('Version is unpublished' if publish else 'Exact archive is already published; verified')


if __name__ == '__main__':
    main()
