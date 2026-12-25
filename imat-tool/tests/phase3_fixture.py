"""Small, explicitly synthetic, completed-run fixture."""
import json
from pathlib import Path

def write(root,name,text):
    path=root/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding="utf-8");return path

def fixture(parent,name="run_001",variant=False,sha=None):
    root=Path(parent)/"expression_only"/name;root.mkdir(parents=True,exist_ok=True)
    info={"status":"complete","kind":"expression_only","control_label":"Control","case_label":"Case","solver":"SCIP","reaction_filter":"raw"}
    if sha:info["model"]={"sha256":sha}
    write(root,"run_info.json",json.dumps(info))
    write(root,"summary.txt","Synthetic test record only.\n")
    write(root,"reaction_activity_matrix.tsv","reaction_id\tC1\tC2\tA1\tA2\nR1\t1\t1\t0\t0\nR2\t0\t0\t1\t1\nR3\t1\t0\t1\t1\n" if not variant else "reaction_id\tC1\tC2\tA1\tA2\nR1\t1\t1\t1\t0\nR2\t0\t0\t1\t0\nR3\t1\t0\t1\t1\n")
    write(root,"sample_groups.tsv","sample_id\tgroup\nC1\tControl\nC2\tControl\nA1\tCase\nA2\tCase\n")
    write(root,"statistics/fisher_all_reactions.tsv","reaction_id\tp_value\tp_adjusted_bh\tcase_minus_control_activity\nR1\t0.02\t0.08\t"+("-0.5" if variant else "-1")+"\nR2\t0.02\t0.08\t"+("0.5" if variant else "1")+"\nR3\t1\t1\t0.5\n")
    write(root,"reporter/reporter_like_all_pathways.tsv","subsystem\treaction_count\treporter_p_corrected\treporter_p_adjusted_bh\nPathway X\t2\t0.02\t0.06\nUndefined\t1\t\t\n")
    write(root,"reaction_subsystem.tsv","reaction_id\tSUBSYSTEM\nR1\tPathway X\nR2\tPathway X\nR3\tUndefined\n")
    return {"path":root,"complete":True,"status":"complete","kind":"expression_only"}

MODEL='<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"><model id="TEST"><listOfSpecies><species id="M1" name="Substrate" compartment="c"/><species id="M2" name="Product" compartment="m"/><species id="M3" name="Neighbour" compartment="m"/></listOfSpecies><listOfReactions><reaction id="R1" name="First" reversible="true"><listOfReactants><speciesReference species="M1" stoichiometry="2"/></listOfReactants><listOfProducts><speciesReference species="M2" stoichiometry="1"/></listOfProducts></reaction><reaction id="R2" name="Second" reversible="false"><listOfReactants><speciesReference species="M2" stoichiometry="1"/></listOfReactants><listOfProducts><speciesReference species="M3" stoichiometry="1"/></listOfProducts></reaction></listOfReactions></model></sbml>'
