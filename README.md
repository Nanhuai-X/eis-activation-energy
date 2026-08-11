# EIS Activation Energy

一个可独立上传到 GitHub、也可直接安装到 Codex 的变温 EIS 活化能分析 skill。

它读取 CHI660E 温度依赖 EIS 数据，拟合 R0 + Rsei//CPEsei + Rct//CPEdl 等效电路，执行 Arrhenius 回归和物理范围检查，并生成 Nyquist、Arrhenius、组间比较图和中文 HTML 报告。

## 目录

~~~text
SKILL.md
requirements.txt
agents/openai.yaml
references/
scripts/
~~~

使用 Codex 时请保留整个目录，不要只复制 SKILL.md。

## 安装

需要 Python 3.9 或更高版本：

~~~powershell
python -m pip install -r requirements.txt
~~~

## 输入格式

建议将数据组织为：

~~~text
data/
├── Li/
│   ├── sample_1/
│   │   ├── 30.txt
│   │   ├── 40.txt
│   │   └── 50.txt
│   └── sample_2/
└── ZIF/
    └── sample_3/
        └── 30.txt
~~~

每个温度文件应为 CHI660E EIS TXT，前 3 个数值列依次为频率、阻抗实部和阻抗虚部。支持带 Freq/Hz 表头和无表头的数值文件。详细布局见 references/data_layout.md。

## 快速运行

~~~powershell
python scripts/run_eis_pipeline.py data --output-dir output
~~~

只分析部分组别：

~~~powershell
python scripts/run_eis_pipeline.py data --groups Li ZIF --output-dir output
~~~

主要输出：

- 各组拟合 JSON
- Nyquist 原始数据/模型叠加图
- 单样品和组合 Arrhenius 图
- 活化能比较图
- EIS_Activation_Energy_Report.html

不要把 ZView 的 fitting.txt 文件当作原始谱图，也不要在未分辨两个弧时人为拆出 Rsei 和 Rct。负活化能、低 R²、CPE 参数触边和扩散尾应在报告中保留为质量警告。

## 验证

~~~powershell
python -m compileall -q scripts
python scripts/run_eis_pipeline.py --help
python scripts/eis_activation.py --help
python scripts/generate_eis_report.py --help
~~~

## 安装到 Codex

将本目录整体复制到：

~~~text
%USERPROFILE%\.codex\skills\eis-activation-energy\
~~~

## 贡献

请阅读 CONTRIBUTING.md。修改数据格式、拟合模型或质量判据时，请同步更新 SKILL.md、references/ 和 README.md。
