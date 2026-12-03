"""Translate the 16 published appendix tables into Laurent monomials."""
import argparse
import json
import re
from pathlib import Path
import sympy as sp

def expression(src):
    src=re.sub(r'\\(?:left|right)\.', '', src)
    src=re.sub(r'\\tarr\s*c|\\earr|\\displaystyle|\\left|\\right|\\[(),;!]|\\\\|\$', '', src)
    src=src.replace(r"\times"," ")
    src=src.replace(r'\pT','p').replace('M_X','X')
    src=re.sub(r'\\(?:bigg|big|Bigg|Big)[lr]?', '',src)
    while r'\frac' in src:
        i=src.rindex(r'\frac')
        match=re.match(r'\\frac\s*\{([^{}]*)\}\s*\{([^{}]*)\}',src[i:])
        if not match:raise ValueError(src)
        src=src[:i]+'(('+match[1]+')/('+match[2]+'))'+src[i+match.end():]
    src=src.translate(str.maketrans({'[':'(',']':')','{':'(','}':')'}))
    tokens=re.findall(r'[0-9]+|[MXpx()+^/\-]',src)
    if ''.join(tokens)!=re.sub(r'\s+','',src):raise ValueError(src)
    out=[]
    for prev,v in zip(['']+tokens,tokens):
        if prev and (prev.isalnum() or prev==')') and (v.isalnum() or v=='('):out.append('*')
        out.append('**' if v=='^' else v)
    return sp.sympify(''.join(out),locals={v:sp.Symbol(v) for v in 'MXpx'})

def build(source,target):
    text=re.sub(r'%[^\n]*','',source.read_text())
    rows=re.findall(r'\$l=(\d)\$\s*&\s*(.*?)\s*&\s*(.*?)\s*\\\\\s*\\hline',text,re.S)
    assert len(rows)==128,len(rows)
    values=[]
    for i,(l,a,b) in enumerate(rows):
        assert int(l)==i%8+1
        for col,s in enumerate((a,b)):
            try:expr=expression(s)
            except Exception as e:raise ValueError((i,col,s)) from e
            values.append(str(expr))
    target.write_text(json.dumps(values,indent=1)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path);p.add_argument('target',type=Path)
    build(**vars(p.parse_args()))
