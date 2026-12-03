import sys, json, math, time
from estimator import *
import os
sets = json.load(open(os.environ.get("MBC_PARAMS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "params", "params_selected.json"))))
sets.append(dict(name="INT-v2", n=2500, q=2**57-13, m=36000, r=100, uniform_secret=True))
which, mode = sys.argv[1], sys.argv[2]
for P in sets:
    if P["name"] != which: continue
    q = int(P["q"]); se = float(P["r"]) / math.sqrt(2 * math.pi)
    Xs = ND.UniformMod(q) if P.get("uniform_secret") else ND.DiscreteGaussian(se)
    params = LWE.Parameters(n=int(P["n"]), q=q, Xs=Xs, Xe=ND.DiscreteGaussian(se), m=int(P["m"]), tag=P["name"])
    print(params, flush=True)
    t0 = time.time()
    deny = ("arora-gb", "bkw")
    if mode == "adps":
        LWE.estimate(params, red_cost_model=RC.ADPS16, deny_list=deny)
    else:
        LWE.estimate(params, deny_list=deny)
    print("time %.0fs" % (time.time() - t0), flush=True)
