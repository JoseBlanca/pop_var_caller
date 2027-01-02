"""swap.py K1.toml KX.toml OUT WHAT: give each read group of KX the one-read-group floor and share (floor), class rates (classes) or both"""
import re,sys
a,b,o,what=sys.argv[1:]; A=open(a).read(); B=open(b).read()
fl=re.search(r'floor = \S+ foreign_share = \S+',A)[0]
row=re.compile(r'mapq_part = (\d+), mate = "(\w+)", chance = (\S+), warrant = ("\w+")')
cl={(m[1],m[2]):(m[3],m[4]) for m in row.finditer(A)}
if what in('floor','both'): B=re.sub(r'floor = \S+ foreign_share = \S+',fl,B)
if what in('classes','both'): B=row.sub(lambda m:f'mapq_part = {m[1]}, mate = "{m[2]}", chance = {cl.get((m[1],m[2]),(m[3],m[4]))[0]}, warrant = {cl.get((m[1],m[2]),(m[3],m[4]))[1]}',B)
open(o,'w').write(B)
