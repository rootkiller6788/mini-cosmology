
import os
BASE = None
def set_base(b):
    global BASE
    BASE = b
def wf(relpath, content):
    import os
    fpath = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(fpath), exist_ok=True)
    with open(fpath, 'w', encoding='utf-8') as f:
        f.write(content)
    return content.count(chr(10))
