"""Publish all per-call timings, retaining validation failures and explanations."""
from collections import Counter
import json
from pathlib import Path
from common import now, sha, write_csv

FIELDS = ['batch','base_case_id','case_id','variant','L','R','join_M','semi_M',
          'physical_output_rows','observed_rows','observed_nonzero_rows',
          'role0_ms','role1_ms','role2_ms','elapsed_ms','elapsed_s',
          'role0_augment_ms','role1_augment_ms','role2_augment_ms','augment_ms','augment_s',
          'status','note','verified','source_join_s','source_join_status']
STATUS = {'pending':'待运行','running':'运行中','passed':'通过',
          'failed_validation':'校验失败','failed_execution':'执行失败',
          'interrupted':'已中断','complete':'已结束','failed':'失败',
          'waiting_for_lock':'等待其他 MPC 测试结束','prepared':'已准备'}


def write_report(out, state):
    out = Path(out)
    rows = [dict(c, elapsed_s=c['elapsed_ms']/1000 if c.get('elapsed_ms') is not None else None,
                 augment_s=c['augment_ms']/1000 if c.get('augment_ms') is not None else None)
            for c in state['cases']]
    write_csv(out/'results.csv', rows, FIELDS)
    # Keep the fitted summary only while it describes this exact timing CSV.
    model_dir = out.parent/'cost_model'
    model_path = model_dir/'cost_model.json'
    section_path = model_dir/'results_section.md'
    model_section = None
    if model_path.is_file() and section_path.is_file():
        model = json.loads(model_path.read_text())
        if model.get('data_sha256') == sha(out/'results.csv'):
            model_section = section_path.read_text()
    counts = Counter(c['status'] for c in rows)
    lines = ['# Semi-join 与 augment_table：修复后的单次测量', '',
             f'更新时间：{now()}（北京时间）。状态：{STATUS.get(state["status"],state["status"])}。', '',
             '进度：'+'；'.join(f'{STATUS.get(k,k)} {v}' for k,v in counts.items())+'。', '',
             '- 第一批 41 个点 × `(1,1)` / `(1,2)` 两组，第二批 17 个原 q0 点和 5 个 18–22 膨胀补测点，共 104 次。',
             '- 每个配置 **0 次预热、1 次正式调用**，两项时间均以 **秒** 为单位，分别取三方耗时最大值。',
             '- `semi_join` 是完整算子的耗时；`augment_table` 是这同一次调用内部的 augment 函数耗时，已包含在 semi_join 总时间中，不能再相加。',
             '- augment 计时从调用前开始，到函数返回结束；包含其内部已有的计时日志写入，不包括外部输入分享、结果揭示或校验。不额外调用 augment，也不增加内部同步屏障。',
             '- 读取、秘密分享、输出揭示和明文校验在计时之外；校验失败保留耗时并注明差异。',
             '- `join_M` 是相同输入的明文 inner join 行数；`semi_M` 是右表存在匹配键的左表行数，保留左表重复行。',
             '- 当前原生算子返回 L 行，未匹配行置零；表中的 `semi_M` 是明文基准，不能与包含占位零行的物理输出行数混用。',
             '- 本轮使用已修复左 payload 取列偏移的版本；`bool2arith` 保持原实现。源码及二进制冻结于 `prepared_augment_20261202/`。',
             '- 18–22 使用已经测过 oblivious join 的 `*_pow2` 新构造输入，不冒充原缺 schema / 跳过的历史输入。',
             '- augment 时间可作为相同 L/R、键分布和列宽下 join on sample count 的 augment 阶段估计依据；此处没有实测完整 join on sample count。成本模型独立拟合，与当前数据一致的模型摘要附在文末。',
             '- 修复前的全量结果保存在 [历史结果](../results_before_augment/results.md)，原时间和校验记录均保留。', '']
    def fmt(v):
        return '—' if v is None else f'{v:.6f}'
    def size(v):
        return f'2^{v.bit_length()-1}' if v >= 32 and v & (v-1) == 0 else str(v)
    for batch, title in [('first','第一批：两种 other 列宽'),('second','第二批：原 q0 和膨胀补测输入')]:
        lines += ['## '+title, '',
                  '| case_id | other 左/右 | L | R | join_M | semi_M | semi_join (s) | augment_table (s) | 状态 |',
                  '| --- | --- | --- | --- | --- | --- | --- | --- | --- |']
        for c in rows:
            if c['batch'] != batch:
                continue
            status = STATUS.get(c['status'], c['status'])
            if c.get('note'):
                status += '（'+c['note']+'）'
            values = [c['case_id'],f'{c["left_other_cols"]}/{c["right_other_cols"]}',
                      size(c['L']),size(c['R']),c['join_M'],c['semi_M'],fmt(c['elapsed_s']),fmt(c['augment_s']),status]
            lines.append('| '+' | '.join(str(v).replace('|',r'\|').replace('\n',' ') for v in values)+' |')
        lines.append('')
    lines += ['原始数据：[results.csv](results.csv)；状态：[status.json](status.json)。', '',
              '各点的三方计时、日志、完整输出和差异摘要保存在 `first/runs/`、`second/runs/`。', '']
    if model_section:
        lines += ['<!-- semi-augment-cost-model:start -->', model_section.rstrip(),
                  '<!-- semi-augment-cost-model:end -->', '']
    temp = out/'results.md.tmp'
    temp.write_text('\n'.join(lines))
    temp.replace(out/'results.md')
