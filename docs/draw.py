"""Regenerate the Chinese CLI reference without overwriting the paper figure."""
from pathlib import Path
from xml.sax.saxutils import escape


def flowchart():
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 470" width="1120" height="470">',
           '<title>VaxScope 命令与输入输出</title>',
           '<rect width="1120" height="470" fill="white"/>']

    def text(x, y, label, size=18, color="#173448", weight=400):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
                   f'font-family="Arial, PingFang SC, Microsoft YaHei, sans-serif" '
                   f'fill="{color}">{escape(label)}</text>')

    text(28, 46, "VaxScope", 32, "#007b71", 700)
    text(218, 44, "从输入表到结果文件", 23, weight=700)
    for x, label in zip((30, 260, 573, 845), ("命令", "准备输入", "执行分析", "优先查看")):
        text(x, 98, label, 17, "#527187", 600)
    rows = [
        ("demo", "内置合成数据", "六项研究留一验证", "synthetic.csv"),
        ("score", "配对表达矩阵与模块成员表", "计算模块秩差", "scores.csv"),
        ("fast", "临床特征、模块分数与结局", "比较临床与联合模型", "benchmark.csv"),
        ("benchmark", "临床特征、RNA 特征与结局", "按研究嵌套选择模型", "choices.csv"),
        ("evidence", "模块成员表与全量检验基因表", "富集检验与多重校正", "enrichment.csv"),
    ]
    for i, (cmd, data, action, output) in enumerate(rows):
        y = 152 + 62*i
        if i % 2 == 0:
            svg.append(f'<rect x="16" y="{y-37}" width="1088" height="60" rx="7" fill="#edf5f6"/>')
        text(30, y, "vaxscope " + cmd, 18, "#00736a", 700)
        text(260, y, data)
        text(573, y, action)
        text(845, y, output, color="#285b86")
        for x in (523, 797):
            svg.append(f'<path d="M{x} {y-6}h20m-6 -6l6 6 -6 6" fill="none" stroke="#5a8796" stroke-width="2"/>')
    text(30, 451, "将 scores.csv 按 id 与参与者表一对一合并，再用 fast 或 benchmark 评估。", 16, "#527187")
    return "\n".join(svg + ["</svg>"])


if __name__ == "__main__":
    Path(__file__).with_name("VaxScope_Flowchart.svg").write_text(flowchart(), encoding="utf-8")
