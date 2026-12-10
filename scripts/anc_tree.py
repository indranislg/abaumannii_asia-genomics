"""Newick parser for the dated ST2 tree (node dicts: name, len, ch, par)."""
import re,numpy as np,pandas as pd
class T: pass
def parse(s):
    s=s.strip().rstrip(';');pos=0;nodes=[]  # each node: dict(name,len,children,parent)
    def newnode(): nodes.append(dict(name='',len=0.0,ch=[],par=None));return len(nodes)-1
    def rd(i=0):
        nonlocal s
        pass
    stack=[];cur=newnode();root=cur;i=0
    tok=re.compile(r'[(),;]|[^(),;:]*:?[0-9.eE+-]*')
    while i<len(s):
        c=s[i]
        if c=='(':
            ch=newnode();nodes[ch]['par']=cur;nodes[cur]['ch'].append(ch);stack.append(cur);cur=ch;i+=1
        elif c==',':
            p=stack[-1];ch=newnode();nodes[ch]['par']=p;nodes[p]['ch'].append(ch);cur=ch;i+=1
        elif c==')':
            cur=stack.pop();i+=1
            m=re.match(r'([^(),;:]*)(?::([0-9.eE+-]+))?',s[i:]);nodes[cur]['name']=m.group(1)
            if m.group(2):nodes[cur]['len']=float(m.group(2))
            i+=m.end()
        else:
            m=re.match(r'([^(),;:]*)(?::([0-9.eE+-]+))?',s[i:]);nodes[cur]['name']=m.group(1)
            if m.group(2):nodes[cur]['len']=float(m.group(2))
            i+=m.end()
    return nodes,root
def load(path):
    nodes,root=parse(open(path).read())
    order=[];st=[root]
    while st:
        u=st.pop();order.append(u);st.extend(reversed(nodes[u]['ch']))
    tips=[u for u in order if not nodes[u]['ch']];ints=[u for u in order if nodes[u]['ch']]
    depth={root:0.0}
    for u in order[1:]:depth[u]=depth[nodes[u]['par']]+nodes[u]['len']
    return nodes,root,order,tips,ints,depth
