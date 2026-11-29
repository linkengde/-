#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""汇总高温RVE导热张量的三seed离散与界面热阻敏感性。"""
from __future__ import annotations
import csv,json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
SOURCE=HERE/"HIGH_TEMPERATURE_EFFECTIVE_CONDUCTIVITY.csv"

def main():
    rows=list(csv.DictReader(SOURCE.open(newline="",encoding="utf-8")))
    groups={}
    for row in rows:
        key=(row["scale"],float(row["temperature_K"]),float(row["interface_resistance_m2_K_W"]))
        groups.setdefault(key,[]).append(row)
    summary_rows=[]
    for (scale,temp,resistance),group in sorted(groups.items()):
        for axis in "xyz":
            field=f"k_{axis}{axis}_W_m_K"
            values=np.asarray([float(x[field]) for x in group])
            summary_rows.append({"scale":scale,"temperature_K":temp,
                "interface_resistance_m2_K_W":resistance,"component":field,
                "seed_count":len(values),"mean_W_m_K":float(values.mean()),
                "sample_std_W_m_K":float(values.std(ddof=1)) if len(values)>1 else None,
                "coefficient_of_variation_percent":float(100*values.std(ddof=1)/values.mean()) if len(values)>1 else None,
                "minimum_W_m_K":float(values.min()),"maximum_W_m_K":float(values.max()),
                "all_three_seeds_present":len({int(x["seed"]) for x in group})==3})
    output=HERE/"HIGH_TEMPERATURE_EFFECTIVE_CONDUCTIVITY_SEED_STATS.csv"
    if summary_rows:
        with output.open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(summary_rows[0]),lineterminator="\n");w.writeheader();w.writerows(summary_rows)
    report={"conductivity_input_csv":SOURCE.name,"summary_groups":len(groups),
        "expected_groups":56,"complete_groups":sum(1 for r in summary_rows if r["all_three_seeds_present"]),
        "scope":"standard deviation across three QSGS seeds; descriptive geometry variability, not population confidence interval",
        "rows":summary_rows}
    (HERE/"HIGH_TEMPERATURE_EFFECTIVE_CONDUCTIVITY_SEED_STATS.json").write_text(
        json.dumps(report,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in report.items() if k!="rows"},indent=2,ensure_ascii=False))

if __name__=="__main__":main()
