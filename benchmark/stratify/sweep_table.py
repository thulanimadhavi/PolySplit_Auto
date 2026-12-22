import re, pathlib, sys
ds_order = ['sainfoin','banana','xjd','potato','hypericum']
NS = [1,3,5,7,9,11]
data = {}
for d in ds_order:
    p = pathlib.Path(f'logs_sweep_{d}.log')
    if not p.exists(): continue
    data[d] = {int(m.group(1)): (float(m.group(2)), m.group(3))
               for m in re.finditer(r'^n=(\d+) ALL-READ ([0-9.]+)\s+selected: (\S+)', p.read_text(), re.M)}
have = [d for d in ds_order if data.get(d)]
w = 11
print(f"{'seeds':>6}" + ''.join(f"{d:>{w}}" for d in have) + f"{'mean':>{w}}")
for n in NS:
    vals = [data[d][n][0] for d in have if n in data[d]]
    if not vals: continue
    print(f"{n:>6}" + ''.join(f"{data[d][n][0]:>{w}.1f}" for d in have) + f"{sum(vals)/len(vals):>{w}.2f}")
print()
print(f"{'best n':>6}" + ''.join(f"{max(data[d].items(), key=lambda kv: kv[1][0])[0]:>{w}}" for d in have))
print(f"{'best':>6}" + ''.join(f"{max(v[0] for v in data[d].values()):>{w}.1f}" for d in have))
print(f"{'n=11':>6}" + ''.join(f"{data[d][11][0]:>{w}.1f}" for d in have))
print(f"{'cost':>6}" + ''.join(f"{data[d][11][0]-max(v[0] for v in data[d].values()):>+{w}.1f}" for d in have))
print()
print("which arm the selector picks, as candidates are added:")
for d in have:
    arms = []
    for n in NS:
        if n not in data[d]: continue
        a = data[d][n][1]
        if not arms or arms[-1][1] != a: arms.append((n, a))
    print(f"  {d:<10} " + '  ->  '.join(f"n>={n}: {a}" for n, a in arms))
