#!/usr/bin/env python3
"""
Resolve multifurcations of a Newick tree into a binary tree by inserting
branches of length --eps (default 1e-6), so that RAxML-NG / EPA-ng accept it.
The groupings present in the input tree are unchanged: every new branch has
(near) zero length and joins taxa that were already in the same polytomy.
The root may keep three children (unrooted binary tree). Support labels are
kept on the original nodes; new nodes get none.

Usage: python3 resolve_polytomies.py IN.tree OUT.tree [--eps 1e-6]
"""
import argparse, re, sys

class N:
    __slots__ = ("ch", "name", "bl")
    def __init__(self, name="", bl=None):
        self.ch, self.name, self.bl = [], name, bl

def parse(s):
    s = s.strip().rstrip(";")
    i, n = 0, len(s)
    tok = re.compile(r"'[^']*'|[^:,()\[\];]*")
    def node():
        nonlocal i
        nd = N()
        if s[i] == "(":
            i += 1
            while True:
                nd.ch.append(node())
                if s[i] == ",":
                    i += 1; continue
                if s[i] == ")":
                    i += 1; break
        m = tok.match(s, i); nd.name = m.group(0); i = m.end()
        if i < n and s[i] == ":":
            m = re.compile(r":([^,()\[\];]*)").match(s, i); nd.bl = m.group(1); i = m.end()
        if i < n and s[i] == "[":
            i = s.index("]", i) + 1
        return nd
    return node()

def resolve(nd, eps, is_root, counter):
    for c in nd.ch:
        resolve(c, eps, False, counter)
    keep = 3 if is_root else 2
    while len(nd.ch) > keep:
        a, b = nd.ch.pop(), nd.ch.pop()
        j = N("", f"{eps:g}"); j.ch = [b, a]
        nd.ch.append(j); counter[0] += 1

def write(nd):
    out = []
    def w(x):
        if x.ch:
            out.append("(")
            for k, c in enumerate(x.ch):
                if k:
                    out.append(",")
                w(c)
            out.append(")")
        out.append(x.name or "")
        if x.bl is not None:
            out.append(":" + x.bl)
    w(nd)
    return "".join(out) + ";\n"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tree"); ap.add_argument("out"); ap.add_argument("--eps", type=float, default=1e-6)
    a = ap.parse_args()
    sys.setrecursionlimit(100000)
    t = parse(open(a.tree).read())
    multi = [0]
    def count(x, root=False):
        if len(x.ch) > (3 if root else 2):
            multi[0] += 1
        for c in x.ch:
            count(c)
    count(t, True)
    added = [0]
    resolve(t, a.eps, True, added)
    open(a.out, "w").write(write(t))
    print(f"{multi[0]} multifurcating nodes resolved with {added[0]} branches of length {a.eps:g}")

if __name__ == "__main__":
    main()
