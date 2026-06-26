"""Build script for mini-friedmann-model - creates all source files."""
import os, sys
BASE = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))

def write_file(relpath, content):
    fpath = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(fpath), exist_ok=True)
    with open(fpath, 'w', encoding='utf-8') as f:
        f.write(content)
    lines = content.count('
')
    print(f"  {relpath}: {lines} lines")

