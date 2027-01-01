# 贡献指南

> 维护者：jinhao mo ｜ 许可证：MIT

感谢你关注并参与 `pylab-science`。本指南说明如何提交问题、改进文档与贡献代码。

## 1. 提交 Issue

提交前请先检索已有 Issue，避免重复。建议包含：

- 问题类型（缺陷 / 功能建议 / 文档勘误 / 依赖兼容）；
- Python 版本、操作系统与 `pylab-check backends` 输出；
- 最小可复现代码、期望行为与实际行为（含完整异常堆栈）；
- 涉及数值计算时给出参考值或理论依据。

安全漏洞请勿在公开 Issue 中披露，按 [SECURITY.md](SECURITY.md) 处理。

## 2. 开发流程

```bash
git clone https://github.com/mjh17749789513/pylab-science.git
cd pylab-science
python -m venv .venv && source .venv/bin/activate
pip install -e '.[dev]'
git checkout -b feat/your-topic
```

修改完成后执行全部门禁：

```bash
pytest -q
python examples/demo.py
pylab-check backends
# 逐行注释校验输出 uncommented=0
```

## 3. Pull Request 要求

- 一个 PR 聚焦单一目标，避免无关改动；
- 新增或修改 `.py` 文件时保证**逐行注释覆盖率 100%**；
- 每个新增公开 API 必须附带正常路径与异常路径测试；
- 同步更新 `docs/API_REFERENCE.md`、`docs/USER_GUIDE.md` 与必要的 `README.md`；
- 不破坏现有公开签名与异常语义；如需破坏性变更，须在描述中说明并更新 `docs/CHANGELOG.md`；
- 提交信息采用约定式格式，例如 `feat(thermo): 添加某某状态方程`、`fix(units): 修正复合单位解析`、`docs: 补充 API 示例`。

PR 描述建议包含：动机、改动摘要、验证命令与结果、关联 Issue。

## 4. 代码审查关注点

| 维度 | 检查项 |
| --- | --- |
| 分层 | 是否遵守 L4 → L3 → L2 → L1 → L0 单向依赖 |
| 单位 | 是否统一 SI、是否正确处理 `Quantity` 与仿射温度 |
| 异常 | 是否使用语义化异常并给出诊断信息 |
| 数值 | 是否有除零、非有限值、退化几何与收敛保护 |
| 依赖 | 新依赖是否放入正确的 extras 分组，是否可优雅降级 |
| 文档 | API 文档与示例是否与实现一致 |
| 注释 | 是否每一行代码均有注释 |

## 5. 行为准则

本项目采用 [Contributor Covenant 2.1](https://www.contributor-covenant.org/version/2/1/code_of_conduct/) 作为行为准则。

我们承诺为所有参与者提供无骚扰、包容、尊重的交流环境。不可接受的行为包括：人身攻击、侮辱性言论、性骚扰、公开或私下跟踪、未经许可披露他人隐私，以及其他在专业场合不合理的冒犯行为。

维护者有权删除、编辑或拒绝不符合准则的评论、提交与 PR，并在必要时暂时或永久封禁参与者。若遭遇或目睹不当行为，请通过仓库私密渠道联系维护者 `jinhao mo`；所有报告将被保密处理。

---

版权所有 (c) 2027 jinhao mo，本项目按 MIT 许可证开源。
