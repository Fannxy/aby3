"""Write the complete L/R/M/time table after every case; never fit a model."""
from collections import Counter
import csv
import html
import json
import math
import os
from pathlib import Path

FIELDS=['batch','case_id','L','R','M','old_11_s','new_11_s','new_12_s',
        'delta_12_minus_11_s','delta_pct','status_11','status_12']
LABELS=['批次','测试点','L','R','M','旧 (1,1) 秒','新 (1,1) 秒','新 (1,2) 秒',
        '配对差值 秒','变化 %','(1,1) 状态','(1,2) 状态']


def seconds(case):
    # A completed call has an observed duration even if output validation fails.
    if not case or case.get('status') in ('pending','running','missing_schema','skipped_nonpow2','skipped_zero_output'):
        return None
    elapsed=case.get('elapsed_ms')
    if isinstance(elapsed,(int,float)) and math.isfinite(elapsed) and elapsed>=0:
        return elapsed/1000
    party_times=[case.get(f'role{i}_ms') for i in range(3)]
    if all(isinstance(t,(int,float)) and math.isfinite(t) and t>=0 for t in party_times):
        return max(party_times)/1000
    return None


def table_rows(state,old):
    grouped={}
    for case in state['cases']:
        key=(case['batch'],case['base_case_id'])
        grouped.setdefault(key,{})[case['variant']]=case
    rows=[]
    for (batch,name),variants in grouped.items():
        primary=variants.get('12') or variants['11']
        a,b=seconds(variants.get('11')),seconds(variants.get('12'))
        pair_verified=all(variants.get(v,{}).get('status')=='passed' and
                          variants.get(v,{}).get('verified')==1 for v in ['11','12'])
        historical=old.get(name) if batch=='first' else None
        rows.append(dict(batch=batch,case_id=name,
            L=primary.get('L',primary.get('historical_L')),
            R=primary.get('R',primary.get('historical_R')),
            M=primary.get('actual_M'),
            old_11_s=historical['elapsed_ms']/1000 if historical else None,
            new_11_s=a,new_12_s=b,
            delta_12_minus_11_s=b-a if pair_verified and a is not None and b is not None else None,
            delta_pct=(b/a-1)*100 if pair_verified and a is not None and a>0 and b is not None else None,
            status_11=variants.get('11',{}).get('status','not_requested'),
            status_12=variants.get('12',{}).get('status','not_requested'),
            note_11=variants.get('11',{}).get('validation_note',''),
            note_12=variants.get('12',{}).get('validation_note','')))
    return rows


def write_report(out,state,old,model_path=None):
    out=Path(out);rows=table_rows(state,old)
    # Presentation notes do not replace the authoritative machine status codes.
    display_rows=[]
    for row in rows:
        display={field:row[field] for field in FIELDS}
        for variant in ['11','12']:
            if row[f'note_{variant}']:
                display[f'status_{variant}']+=f'（{row[f"note_{variant}"]}）'
        display_rows.append(display)
    def formatted(value):
        if value is None:return '—'
        if isinstance(value,float):return f'{value:.6f}'
        return str(value)
    # The running benchmark retains its frozen report writer. A separate live
    # publisher may update presentation without touching the measured process.
    suffix=f'.publisher-{os.getpid()}.tmp'
    temp=out/('all_points.csv'+suffix)
    with temp.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=FIELDS,lineterminator='\n')
        writer.writeheader();writer.writerows(display_rows)
    temp.replace(out/'all_points.csv')
    counts=dict(Counter(r['status'] for r in state['cases']))
    note=('旧 (1,1) 为历史 1 次预热 + 5 次正式均值；新两组为同一当前二进制、0 次预热 + 1 次正式。'
          '时间列保留已取得的完整调用耗时，包括校验失败点；请结合状态判断，不代表输出正确。'
          '配对差值仅在两组完整校验均通过时给出；单次差值包含运行噪声。'
          '— 表示尚未取得完整三方调用时间；missing_schema 的 M 未实测。')
    note += ('有效的新测量已用于拟合模型：'+str(model_path)) if model_path else '未进行模型拟合。'
    status=f"批次状态：{state['status']}；覆盖：{json.dumps(counts,ensure_ascii=False)}"
    md=['全部测试点 L/R/M/time 汇总',status,note,'',
        '| '+' | '.join(LABELS)+' |','| '+' | '.join(['---']*len(FIELDS))+' |']
    md += ['| '+' | '.join(formatted(r[f]) for f in FIELDS)+' |' for r in display_rows]
    path=out/('all_points.txt'+suffix);path.write_text('\n'.join(md)+'\n');path.replace(out/'all_points.txt')
    body=''.join('<tr>'+''.join('<td>'+html.escape(formatted(row[f]))+'</td>' for f in FIELDS)+'</tr>' for row in display_rows)
    headers=''.join('<th>'+html.escape(label)+'</th>' for label in LABELS)
    refresh='<meta http-equiv="refresh" content="30">' if state['status']=='running' else ''
    page=f'''<!doctype html><html lang="zh"><meta charset="utf-8">{refresh}
<title>Oblivious join 测试结果</title><style>
body{{font:14px system-ui,sans-serif;margin:24px;color:#17212b}}table{{border-collapse:collapse;width:100%}}
th,td{{padding:8px;border:1px solid #d9e0e7;text-align:right;white-space:nowrap}}
th{{background:#edf3f8;position:sticky;top:0}}td:nth-child(2){{text-align:left}}
tr:nth-child(even){{background:#f8fafc}}p{{max-width:1100px;line-height:1.6}}
</style><h1>全部测试点 L/R/M/time</h1><p>{html.escape(status)}</p><p>{html.escape(note)}</p>
<table><thead><tr>{headers}</tr></thead><tbody>{body}</tbody></table></html>'''
    path=out/('all_points.html'+suffix);path.write_text(page);path.replace(out/'all_points.html')
