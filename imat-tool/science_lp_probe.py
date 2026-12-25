"""Full reference Human-GEM LP checks; no modification to model/results."""
import argparse,json,sys
from pathlib import Path
import numpy as np
from scipy import sparse
from science_model import read_model,lp,react_obj
from model_validation import EXPECTED_SHA256

def native_only(m,seconds):
    from native_milp import Problem
    from native_highs_lp import solve_highs_lp
    n=len(m.reactions);z=np.zeros(m.S.shape[0]);atp=react_obj(m,"MAR03964")
    tests=[("reference_feasibility",np.zeros(n),m.S,z,z,None,0.),
           ("ATP_hydrolysis_FBA_max",atp,m.S,z,z,atp,1000.),
           ("ATP_hydrolysis_FVA_min", -atp,m.S,z,z,atp,0.),
           ("ATP_hydrolysis_FVA_min_retained_90_percent",-atp,
            sparse.vstack([m.S,sparse.csr_matrix(atp.reshape(1,-1))],format="csr"),
            np.r_[z,900.],np.r_[z,np.inf],atp,900.)]
    results={}
    for name,c,A,lo,hi,measure,expected in tests:
        p=Problem(A,m.lb,m.ub,lo,hi,("continuous",)*n,tuple(m.reactions),c)
        try:
            x,status,message=solve_highs_lp(p,seconds)
            value=None if x is None else float((c if measure is None else measure)@x)
            residue=None if x is None else float(np.max(np.abs(m.S@x)))
            passed=bool(status=="optimal" and np.isclose(value,expected,rtol=0.,atol=1e-5))
            results[name]={"status":status,"value":value,"expected":expected,"residual":residue,"engine":"Native highspy LP","message":message,"pass":passed}
        except Exception as exc:
            results[name]={"status":"error","message":str(exc),"engine":"Native highspy LP","pass":False}
        print(name+": "+str(results[name]),flush=True)
    return results

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--model",type=Path,default=Path(__file__).resolve().parent/"model"/"Human-GEM-1.12.0.xml")
    parser.add_argument("--seconds",type=int,default=60)
    parser.add_argument("--native-highs-only",action="store_true",help="Strict native HiGHS only; no SciPy/CPLEX fallback.")
    args=parser.parse_args()
    m=read_model(args.model,EXPECTED_SHA256)
    if args.native_highs_only:
        results=native_only(m,args.seconds)
        passed=all(s["pass"] for s in results.values())
        print(json.dumps({"model_sha256":m.sha,"scope":"native HiGHS LP tests only","fallback_allowed":False,"tests":results},indent=2,allow_nan=False))
        print("NATIVE HIGHS LP CHECK "+("PASS" if passed else "FAIL"))
        return 0 if passed else 1
    results={}
    for name,c in [("reference_feasibility",None),("ATP_hydrolysis_FBA",react_obj(m,"MAR03964"))]:
        s=lp(m,m.lb,m.ub,objective=c,seconds=args.seconds)
        results[name]={k:v for k,v in s.items() if k!="x"}
    print(json.dumps({"model_sha256":m.sha,**results},indent=2,allow_nan=False))
    return 0 if all(s["status"]=="optimal" for s in results.values()) else 1
if __name__=="__main__":sys.exit(main())
