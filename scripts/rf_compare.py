#!/usr/bin/env python3
"""Unrooted Robinson-Foulds comparison of two Newick trees (no dependencies).
usage: python3 rf_compare.py gubbins_549_ft.final_tree.tre iqtree.treefile [min_support] [min_len]
 min_support: collapse internal edges of tree 2 with support < value (IQ-TREE UFBoot/aLRT label, e.g. 95). default 0 = none
 min_len    : collapse internal edges shorter than this in either tree (default 1e-6, i.e. zero-length only)"""
import re,sys
class N:
    def __init__(s): s.ch=[];s.name=None;s.bl=0.0
def parse(s):
    root=N();cur=root;stack=[];par={}
    for m in re.finditer(r"[(),;]|[^(),;:]+|:[^(),;]+",s.strip()):
        t=m.group()
        if t=='(':
            n=N();par[n]=cur;cur.ch.append(n);stack.append(cur);cur=n
        elif t==',':
            cur=stack[-1];n=N();par[n]=cur;cur.ch.append(n);cur=n
        elif t==')': cur=stack.pop()
        elif t.startswith(':'): cur.bl=float(t[1:])
        elif t!=';': cur.name=t
    return root
def splits(root,min_support=0.0,min_len=1e-6,use_support=False):
    tips=[];
    def lv(n):
        if not n.ch: n.L=frozenset([n.name]);tips.append(n.name)
        else:
            n.L=frozenset()
            for c in n.ch: lv(c); n.L|=c.L
    lv(root); allt=frozenset(tips); S=set()
    def go(n,top):
        for c in n.ch:
            if c.ch:
                sup=None
                if use_support and c.name:
                    try: sup=float(c.name.split('/')[-1])
                    except: pass
                keep=c.bl>min_len and not (sup is not None and sup<min_support)
                a=c.L; b=allt-a
                if keep and 2<=len(a)<=len(allt)-2: S.add(min(a,b,key=lambda x:(len(x),sorted(x))))
            go(c,False)
    go(root,True)
    return allt,S
a=parse(open(sys.argv[1]).read()); b=parse(open(sys.argv[2]).read())
ms=float(sys.argv[3]) if len(sys.argv)>3 else 0; ml=float(sys.argv[4]) if len(sys.argv)>4 else 1e-6
t1,s1=splits(a,0,ml); t2,s2=splits(b,ms,ml,True)
assert t1==t2, f"tip sets differ: {len(t1^t2)} labels"
sh=len(s1&s2); rf=len(s1^s2); mx=len(s1)+len(s2)
print(f"tips {len(t1)} | internal splits: tree1 {len(s1)}, tree2 {len(s2)} | shared {sh}")
print(f"RF = {rf}; normalised RF = {rf/mx:.4f}; shared fraction of tree1 splits = {sh/len(s1):.3f}")
