"""Publish all per-call timings, retaining validation failures and explanations."""
from collections import Counter
from pathlib import Path
from common import now, write_csv

FIELDS = ['batch','base_case_id','case_id','variant','L','R','join_M','semi_M',
          'physical_output_rows','observed_rows','observed_nonzero_rows',
          'role0_ms','role1_ms','role2_ms','elapsed_ms','elapsed_s',
          'status','note','verified','source_join_s','source_join_status']
STATUS = {'pending':'待运行','running':'运行中','passed':'通过',
          'failed_validation':'校验失败','failed_execution':'执行失败',
          'interrupted':'已中断','complete':'已结束','failed':'失败',
          'waiting_for_lock':'等待其他 MPC 测试结束','prepared':'已准备'}


def write_report(out, state):
    out = Path(out)
    rows = [dict(c, elapsed_s=c['elapsed_ms']/1000 if c.get('elapsed_ms') is not None else None)
            for c in state['cases']]
    write_csv(out/'results.csv', rows, FIELDS)
    counts = Counter(c['status'] for c in rows)
    lines = ['# Semi-join：复用 oblivious join 输入的单次测量', '',
             f'更新时间：{now()}（北京时间）。状态：{STATUS.get(state["status"],state["status"])}。', '',
             '进度：'+'；'.join(f'{STATUS.get(k,k)} {v}' for k,v in counts.items())+'。', '',
             '- 第一批 41 个点 × `(1,1)` / `(1,2)` 两组，第二批 17 个原 q0 点和 5 个 18–22 膨胀补测点，共 104 次。',
             '- 每个配置 **0 次预热、1 次正式调用**，时间为三方 `semi_join()` 耗时最大值，单位 **秒**。',
             '- 读取、秘密分享、输出揭示和明文校验在计时之外；校验失败保留耗时并注明差异。',
             '- `join_M` 是相同输入的明文 inner join 行数；`semi_M` 是右表存在匹配键的左表行数，保留左表重复行。',
             '- 当前原生算子返回 L 行，未匹配行置零；表中的 `semi_M` 是明文基准，不能与包含占位零行的物理输出行数混用。',
             '- 保持现有生产算子实现。`(1,2)` 下左 payload 的选择可能取到填充列；按实际输出校验并记录，不修改结果或屏蔽错误。',
             '- 18–22 使用已经测过 oblivious join 的 `*_pow2` 新构造输入，不冒充原缺 schema / 跳过的历史输入。',
             '- 本轮不拟合模型。', '']
    def fmt(v):
        return '—' if v is None else f'{v:.6f}'
    def size(v):
        return f'2^{v.bit_length()-1}' if v >= 32 and v & (v-1) == 0 else str(v)
    for batch, title in [('first','第一批：两种 other 列宽'),('second','第二批：原 q0 和膨胀补测输入')]:
        lines += ['## '+title, '',
                  '| case_id | other 左/右 | L | R | join_M | semi_M | semi_join (s) | 状态 |',
                  '| --- | --- | --- | --- | --- | --- | --- | --- |']
        for c in rows:
            if c['batch'] != batch:
                continue
            status = STATUS.get(c['status'], c['status'])
            if c.get('note'):
                status += '（'+c['note']+'）'
            values = [c['case_id'],f'{c["left_other_cols"]}/{c["right_other_cols"]}',
                      size(c['L']),size(c['R']),c['join_M'],c['semi_M'],fmt(c['elapsed_s']),status]
            lines.append('| '+' | '.join(str(v).replace('|',r'\|').replace('\n',' ') for v in values)+' |')
        lines.append('')
    lines += ['原始数据：[results.csv](results.csv)；状态：[status.json](status.json)。', '',
              '各点的三方计时、日志、完整输出和差异摘要保存在 `first/runs/`、`second/runs/`。', '']
    temp = out/'results.md.tmp'
    temp.write_text('\n'.join(lines))
    temp.replace(out/'results.md')
