
import os, math
BASE = os.path.dirname(os.path.abspath(__file__))
def M_PI(): return math.pi
FP = None
def start(path):
    global FP
    d = os.path.dirname(path)
    if d: os.makedirs(d, exist_ok=True)
    FP = open(path, 'w', encoding='utf-8')
def w(line):
    FP.write(line + '\n')
def end():
    FP.close()
