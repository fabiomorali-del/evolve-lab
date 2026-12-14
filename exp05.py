import sys, json, time
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
import numpy as np
from evolve_lab.codes import verify_code
from evolve_lab.qr import qr_generator, code_from_generator
from evolve_lab.qr_fix import find_extension
from evolve_lab.tabu import tabu_search

print("="*78); print("EXP05 -- tabu com semente QR CORRETA [18,9,6] (512 palavras)"); print("="*78)
g,k,Q = qr_generator(17)
sub = np.array(sorted(code_from_generator(g,17)), dtype=np.uint64)
ext = find_extension(sub, 17, 5)
qr17 = np.array(sorted({int(w) for w in ext}), dtype=np.uint64)
seed18 = np.array(sorted({int((int(w)<<1)|(int(w).bit_count()&1)) for w in qr17}), dtype=np.uint64)
v=verify_code([int(w) for w in seed18],18,6)
print(f"semente [18,9,6]: {v.size} palavras, dmin={v.min_distance} ({v.status})")
print("publicado A2(18,6) >= 512\n")
best=0
for s in (1,2,3):
    t0=time.time()
    cs=tabu_search(18,6,seed_words=seed18,seconds=45.0,seed=s,verbose=False)
    vv=verify_code([int(w) for w in cs.words],18,6)
    print(f"  semente={s}: {vv.status} tamanho={vv.size} dmin={vv.min_distance} ({time.time()-t0:.0f}s)")
    if vv.status=="VALID" and vv.size>best: best=vv.size
lo=512
print(f"\nMELHOR: {best}  -> " + ("RECORDE! supera 512" if best>lo else "empata 512 (nenhuma folga acima da estrutura QR)" if best==lo else f"abaixo de {lo}"))
json.dump({"seed_size":v.size,"best":best,"published":lo}, open('/home/fabio/evolve-lab/results/exp05.json','w'), indent=1)
