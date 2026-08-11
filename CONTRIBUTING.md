# Contributing

本仓库只维护变温 EIS 活化能 skill。

提交修改前：

~~~powershell
python -m compileall -q scripts
python scripts/run_eis_pipeline.py --help
~~~

修改输入格式、等效电路、Arrhenius 回归或质量判据时，请同步更新 SKILL.md、references/ 和 README.md。参考资料应保持来源清楚，不要提交原始实验数据、生成报告、缓存、密钥或设备隐私信息。

请保持所有文档和元数据为 UTF-8 编码，提交消息建议使用 feat:、fix:、docs: 或 test: 开头。
