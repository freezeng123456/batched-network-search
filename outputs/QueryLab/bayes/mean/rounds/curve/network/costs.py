"""Consolidate timing from protocol stages. Each charge is CPU, wall, calls."""
import json
from pathlib import Path
from collections import defaultdict
d=Path('records')
read=lambda f:json.loads((d/f).read_text())
def item(obj):
    return [obj['cpu'],obj['wall']]
def total(xs):
    return [sum(row[i] for row in xs) for i in range(2)]
def div(x,n):
    return [v/n for v in x]
def aggregate():
    out={}
    stages={}
    for graph in ('development','star','held'):
        run=read('time_'+graph+'.json')
        cost=run['charges']
        stages[graph]=item(run)
        group=out[graph]={}
        for name in ('init','density.training','first_design','first_condition','tune','eval.bank','eval.no_feedback','eval.trajectories','eval.data'):
            matching=[v for k,v in cost.items() if k==name or k.startswith(name+'.')]
            if matching:group[name]=total(matching)
        if graph!='development':
            stages['replay_'+graph]=item(read('checks_'+graph+'.json')['time'])
            policies=defaultdict(list)
            for k,v in cost.items():
                if k.startswith('eval.') and k[5].isdigit():
                    assert v[2]==128
                    policies[k.rsplit('.',1)[0]].append(v)
            group['time_by_unique_setting']={k:total(x) for k,x in policies.items()}
            group['total_unique']=total([x for r in policies.values() for x in r])
            group['bank_ms_per_path_shared']=div(group['eval.bank'],8.192)
            group['avg_ms_per_path_excluding_common']=div(group['total_unique'],8.192*len(policies))
            groups=defaultdict(list)
            for k,v in cost.items():
                if k.startswith('eval.') and k[5].isdigit():
                    groups[k.split('.')[-1]].append(v)
            group['avg_ms_stages_excluding_common']={k:div(total(v),len(v)*8.192) for k,v in groups.items()}
    stages['diagnostic']=item(read('diagnosis.json')['time'])
    stages['prior_check']=[35.18,339.11]
    out['stages_seconds']=stages
    out['accounted_seconds']=total(stages.values())
    (d/'costs.json').write_text(json.dumps(out,indent=2)+'\n')
    return out
if __name__=='__main__':
    o=aggregate()
    for k,v in o['stages_seconds'].items():
        print(k,*(round(x,3) for x in v))
    print('sum',o['accounted_seconds'])
    for k in ('star','held'):
        print(k,*[o[k].get(j) for j in ('density.training','bank_ms_per_path_shared','avg_ms_stages_excluding_common')])

