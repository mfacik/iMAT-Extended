"""Serialize one original MILP; benchmark each selected backend in a cold process."""
from __future__ import annotations
import argparse,json,os,subprocess,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from native_milp import Problem
from science_milp import construct,solve,load_inputs,save_result
from phase6_omics import sha
from phase7_profile import sample as profile_process
from phase8_validation import jaccard
from phase7_workflows import versions
SOLVERS=("GLPK","SCIP","HIGHS","CBC","GUROBI","CPLEX")

def write_problem(p,path):
    A=sparse.csr_matrix(p.A)
    np.savez_compressed(path,data=A.data,indices=A.indices,indptr=A.indptr,shape=np.asarray(A.shape),lb=p.lb,ub=p.ub,row_lb=p.row_lb,row_ub=p.row_ub,
                        types=np.asarray(p.types,dtype=str),names=np.asarray(p.names,dtype=str),c=p.c)
def read_problem(path):
    with np.load(path,allow_pickle=False) as z:
        A=sparse.csr_matrix((z["data"],z["indices"],z["indptr"]),shape=tuple(z["shape"].tolist()))
        p=Problem(A,z["lb"],z["ub"],z["row_lb"],z["row_ub"],tuple(z["types"].tolist()),tuple(z["names"].tolist()),z["c"])
    if p.A.shape!=(len(p.row_lb),len(p.names)) or len(set(p.names))!=len(p.names) or len(p.lb)!=len(p.names) or len(p.ub)!=len(p.names) or len(p.c)!=len(p.names):raise ValueError("Invalid problem dimensions.")
    return p
def prepare(req,out):
    from troppo.methods.reconstruction.imat import IMAT
    if req["scope"]=="toy":
        S=sparse.csr_matrix([[1.,-1.,0.],[0.,1.,-1.]])
        lb=np.zeros(3);ub=np.ones(3)*10;v=np.array([5.,5.,0.]);low=1.;high=3.;ids=["toy_source","toy_internal","toy_sink"]
        recorded=None;baseline=None;info={"scope":"synthetic original-TROPPO toy"}
    else:
        r,m,v,low,high,recorded=load_inputs(req);S=m.S;lb=m.lb;ub=m.ub;ids=m.reactions
        baseline=r.matrix[req["sample"]].reindex(ids).to_numpy(int).tolist();info={"scope":"recorded original TROPPO replay","model_sha256":m.sha,"source_sha256":r.source_files,"sample":req["sample"]}
    start=time.monotonic();p,counts=construct(IMAT.generate_imat_problem,S,lb,ub,v,low,high,1.)
    out.mkdir(parents=True,exist_ok=True);path=out/"problem.npz";write_problem(p,path)
    meta={**info,**counts,"reaction_ids":ids,"recorded_objective":recorded,"baseline_mask":baseline,"problem_sha256":sha(path),"construction_seconds":time.monotonic()-start,
          "rows":p.A.shape[0],"variables":p.A.shape[1],"nonzeros":p.A.nnz,"low":low,"high":high,"epsilon":1.}
    save_result(out,{},meta)
def trial(problem,digest,solver,seconds,out,reaction_ids):
    if solver not in SOLVERS:raise ValueError("Unknown solver.")
    if sha(problem)!=digest:raise ValueError("Serialized problem SHA mismatch.")
    p=read_problem(problem);t=time.monotonic()
    x,status=solve(p,solver,seconds)
    elapsed=time.monotonic()-t
    meta={"solver":solver,"status":status,"solve_seconds":elapsed,"objective":None,"gap_percent":None,"problem_sha256":digest}
    frames={}
    if x is not None and status=="optimal":
        score=float(p.c@x);p.validate(x,score);v=x[:len(reaction_ids)]
        frames["flux_activity"]=pd.DataFrame({"reaction_id":reaction_ids,"flux":v,"active":(abs(v)>=1e-8).astype(int)})
        meta.update(objective=score,active_reactions=int((abs(v)>=1e-8).sum()),original_rows_verified=True)
    save_result(out,frames,meta)

def process(args,log,timeout):
    env=dict(os.environ,PYTHONUNBUFFERED="1",SYMPY_USE_CACHE="no",IMAT_SOLVER_THREADS="1",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    start=time.monotonic();rss=cpu=None;timed=False
    with Path(log).open("w",encoding="utf-8") as f:
        p=subprocess.Popen(args,stdout=f,stderr=subprocess.STDOUT,env=env,cwd=Path(__file__).resolve().parent)
        try:
            while p.poll() is None:
                if time.monotonic()-start>timeout:p.kill();p.wait();timed=True;break
                m,c=profile_process(p.pid)
                if m is not None:rss=max(rss or 0,m)
                if c is not None:cpu=c
                time.sleep(.2)
        finally:
            if p.poll() is None:p.kill();p.wait()
    return {"worker_status":"wall_clock_limit" if timed else "completed" if p.returncode==0 else "worker_failed","returncode":p.returncode,"wall_seconds":time.monotonic()-start,"peak_sampled_rss_bytes":rss,"last_cpu_seconds":cpu}

def benchmark(req,out,progress=None):
    solvers=req["solvers"];seconds=int(req.get("seconds",300));repeats=int(req.get("repeats",1))
    if not isinstance(solvers,list) or not 1<=len(solvers)<=6 or len(set(solvers))!=len(solvers) or not set(solvers)<=set(SOLVERS) or not 30<=seconds<=7200 or not 1<=repeats<=3:raise ValueError("Select unique solvers, 30–7200 s per trial, 1–3 repetitions.")
    out=Path(out);capture=out/"capture";capture.mkdir(parents=True,exist_ok=False)
    request=capture/"request.json";request.write_text(json.dumps(req,indent=2),encoding="utf-8")
    command=[sys.executable,str(Path(__file__).resolve())]
    m=process(command+["prepare","--request",str(request),"--output",str(capture)],capture/"worker.log",300)
    if m["worker_status"]!="completed":raise RuntimeError("MILP construction failed; see "+str(capture/"worker.log"))
    meta=json.loads((capture/"result.json").read_text());rows=[];masks={}
    for n in range(repeats):
        for solver in solvers:
            name=f"{solver.lower()}_{n+1}";d=out/name;d.mkdir()
            if progress:progress(name,len(rows),len(solvers)*repeats)
            s=process(command+["trial","--problem",str(capture/"problem.npz"),"--metadata",str(capture/"result.json"),"--solver",solver,"--seconds",str(seconds),"--output",str(d)],d/"worker.log",seconds+15)
            result=d/"result.json";r=json.loads(result.read_text()) if result.is_file() else {}
            row={"trial":name,"solver":solver,"repeat":n+1,"status":"missing_result","objective":None,**s,**r}
            if s["worker_status"]!="completed":row.update(status=s["worker_status"],objective=None)
            if row.get("status")=="optimal" and (d/"flux_activity.tsv").is_file():
                a=pd.read_csv(d/"flux_activity.tsv",sep="\t").active.to_numpy(bool);masks[name]=a
                if meta["recorded_objective"] is not None:
                    row["matches_recorded_objective"]=abs(row["objective"]-meta["recorded_objective"])<=1e-5
                    row["jaccard_to_recorded_mask"]=jaccard(a,meta["baseline_mask"])
            rows.append(row)
            pairs=[]
            for i,a in enumerate(masks):
                for b in list(masks)[i+1:]:
                    aa=next(x for x in rows if x["trial"]==a);bb=next(x for x in rows if x["trial"]==b)
                    pairs.append({"trial_a":a,"trial_b":b,"same_objective":abs(aa["objective"]-bb["objective"])<=1e-5,"mask_jaccard":jaccard(masks[a],masks[b])})
            report={k:v for k,v in meta.items() if k not in ("reaction_ids","baseline_mask")}
            report.update(state="finished" if len(rows)==len(solvers)*repeats else "running",package_versions=versions(),threads_requested=1,trial_count=len(rows),
                note="Only proven and independently checked optimal solutions are compared. Solver-reported MIP gap is not exposed by every adapter and is left unknown. Time includes API model construction and optimization; wall time also includes process startup. Different masks at same optimum can be alternatives; no biological equivalence claimed.")
            save_result(out,{"solver_benchmark":pd.DataFrame(rows),"pairwise_activity":pd.DataFrame(pairs,columns=["trial_a","trial_b","same_objective","mask_jaccard"])},report)
    return rows
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("action",choices=["prepare","trial"]);p.add_argument("--request",type=Path);p.add_argument("--problem",type=Path);p.add_argument("--metadata",type=Path);p.add_argument("--solver");p.add_argument("--seconds",type=int);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    if a.action=="prepare":prepare(json.loads(a.request.read_text(encoding="utf-8")),a.output)
    else:
        d=json.loads(a.metadata.read_text(encoding="utf-8"));trial(a.problem,d["problem_sha256"],a.solver,a.seconds,a.output,d["reaction_ids"])
