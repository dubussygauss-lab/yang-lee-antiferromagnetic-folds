import numpy as np, time
exec(open('cont.py').read().split('print("=== continuation')[0])

print("=== mechanism: how do the two T points die at a* ? (L=4, square) ===")
z,f=seedT(4); a=0.30
rows=[]
for atarget in [0.30,0.50,0.60,0.65,0.670,0.680,0.6835,0.68380,0.683845]:
    # continue in small steps
    while a<atarget-1e-9:
        st=min(0.005,atarget-a); z2,f2=refine(4,a+st,z)
        if f2<1e-18: a+=st; z=z2
        else: break
    rows.append((a,z,resid(4,a,z)))
print("      a          T point z                     |Im z|        separation of the pair")
for a_,z_,r_ in rows:
    print(f"   {a_:8.6f}   {z_.real:+.6e}{z_.imag:+.6e}j   {abs(z_.imag):.3e}   {2*abs(z_.imag):.3e}")
print("\n   -> the conjugate pair collides ON the negative real axis and annihilates.")

print("\n=== extend to L=7 (128x128) ===")
t0=time.time(); z7,f7=seedT(7)
if f7<1e-18:
    a=0.30; step=0.01
    while step>1e-5 and a<1.2:
        z2,f2=refine(7,a+step,z7)
        if f2<1e-18 and abs(z2.imag)>1e-13: a+=step; z7=z2
        else: step/=2
    print(f"   L=7: a*={a:.5f}   z at a* = {z7:.6e}   [{time.time()-t0:.0f}s]")
else:
    print(f"   L=7: no clean T point at a=0.30 (res {f7:.1e})")

print("\n=== summary a*(L) ===")
print("   L :   4        5        6        7")
