"""Sigma for up to 128 integers <2^62: primorial gcd screen, deterministic
Miller-Rabin (<2^64), Brent rho; sigma from prime exponents."""
import os
from math import gcd,isqrt,cbrt
# primes <1000 via sieve; primorial for one-gcd small-factor screen
_f=bytearray(b"\1")*1000;_f[:2]=b"\0\0"
for _i in range(2,32):
 if _f[_i]:_f[_i*_i:: _i]=b"\0"*len(_f[_i*_i::_i])
P=[i for i in range(1000) if _f[i]];PRIM=1
for _p in P:PRIM*=_p
def prime(n):
 if n<2:return False
 for p in(2,3,5,7,11,13,17,19,23,29,31,37):
  if n%p==0:return n==p
 d=n-1;s=(d&-d).bit_length()-1;d>>=s
 for a in(2,325,9375,28178,450775,9780504,1795265022):
  a%=n
  if not a:continue
  x=pow(a,d,n)
  if x in(1,n-1):continue
  for _ in range(s-1):
   x=x*x%n
   if x==n-1:break
  else:return False
 return True
def rho(n):
 if n%2==0:return 2
 for c in(1,2,3,5,7,11,13,17):
  y=2;r=1;q=1;g=1
  while g==1:
   x=y
   for _ in range(r):y=(y*y+c)%n
   k=0
   while k<r and g==1:
    ys=y
    for _ in range(min(128,r-k)):
     y=(y*y+c)%n;q=q*(x-y)%n
    g=gcd(q,n);k+=128
   r<<=1
  if g==n:
   g=1
   while g==1:
    ys=(ys*ys+c)%n;g=gcd(x-ys,n)
  if g!=n:return g
 return n
def fac(n,out):
 st=[n]
 while st:
  v=st.pop()
  if v==1:continue
  if prime(v):out.append(v);continue
  r=isqrt(v)
  if r*r==v:st+=r,r;continue
  # revised: cube shortcut so prime cubes never reach rho
  r=round(cbrt(v))
  if r>1 and r*r*r==v:st+=r,r,r;continue
  d=rho(v);st+=d,v//d
def sigma(x):
 fs=[];g=gcd(x,PRIM);rest=x
 if g>1:
  for p in P:
   while rest%p==0:fs.append(p);rest//=p
   while g%p==0:g//=p
   if g==1:break
 if rest>1:fac(rest,fs)
 fs.sort();ans=1;i=0
 while i<len(fs):
  j=i
  while j<len(fs) and fs[j]==fs[i]:j+=1
  ans*=(fs[i]**(j-i+1)-1)//(fs[i]-1);i=j
 return ans
def main():
 d=os.environ.get("MAKEFUN_INPUT_DIR","/input");o=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 names=[f for f in os.listdir(d) if f.endswith(".in")]
 if not names:return
 data=open(os.path.join(d,names[0]),"rb").read().split()
 nums=[int(t) for t in data[1:1+int(data[0])]]
 cache={};lines=[]
 for x in nums:
  if x not in cache:cache[x]=str(sigma(x))
  lines.append(cache[x])
 os.makedirs(o,exist_ok=True)
 open(os.path.join(o,names[0][:-3]+".out"),"w").write("\n".join(lines)+"\n")
if __name__=="__main__":main()
