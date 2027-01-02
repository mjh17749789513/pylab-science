"""逐行注释覆盖率校验工具：扫描 src/ 下全部 .py 文件，报告无注释的语句（逻辑行）。

判定规则（tokenize 逻辑行级）：
  - 空行、纯注释行、docstring 行不计入代码行；
  - 一条语句（可跨多物理行，如装饰器 + 函数签名、跨行字符串）视为一个单元，
    其中任一物理行含 `#` 即视为"已注释"；
  - 输出 `code_lines=<语句数> uncommented=<未注释语句数>`，发布门禁要求 `uncommented=0`。

用法（在仓库根执行）:
    python tools/check_comments.py
"""  # 模块文档字符串

import io  # 导入 IO 用于 tokenize 流
import tokenize  # 导入 tokenize 用于逻辑行分组
from pathlib import Path  # 导入路径处理

root = Path(__file__).resolve().parent.parent / "src"  # 源码根目录（仓库 src/）
total, missing = 0, []  # 语句计数与未注释语句清单
for path in sorted(root.rglob("*.py")):  # 遍历全部源码文件
    text = path.read_text(encoding="utf-8")  # 读取源码文本
    lines = text.splitlines()  # 按行拆分
    # 第一遍：收集 docstring 所在物理行（不计入代码语句）
    import ast  # 局部导入 AST 解析
    tree = ast.parse(text)  # 解析 AST
    doc_lines = set()  # docstring 所在物理行集合
    for node in ast.walk(tree):  # 遍历全部节点
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):  # 可带 docstring 的节点
            if node.body and isinstance(node.body[0], ast.Expr) and isinstance(node.body[0].value, ast.Constant) and isinstance(node.body[0].value.value, str):  # 首语句为字符串常量
                d = node.body[0]  # docstring 表达式
                doc_lines.update(range(d.lineno, (d.end_lineno or d.lineno) + 1))  # 记录行区间
    # 第二遍：用 tokenize 把物理行聚合成逻辑行（语句），判定每条语句是否含注释
    logical: list = []  # 收集 (起始行, 结束行) 语句区间
    cur_start = None  # 当前语句起始行
    cur_end = None  # 当前语句结束行
    for tok in tokenize.generate_tokens(io.StringIO(text).readline):  # 逐 token 扫描
        if tok.type == tokenize.NEWLINE:  # 逻辑行结束（物理换行 NL 不拆分语句）
            if cur_start is not None and cur_end is not None:  # 存在未收束的语句
                logical.append((cur_start, cur_end))  # 收束
            cur_start, cur_end = None, None  # 重置
            continue  # 继续
        if tok.type == tokenize.NL:  # 非逻辑换行（括号内续行、空行、注释行后）
            continue  # 不推进语句状态
        if tok.type in (tokenize.DEDENT, tokenize.INDENT, tokenize.ENDMARKER, tokenize.COMMENT):  # 结构性 token 不推进语句
            continue  # 继续
        if tok.type == tokenize.STRING and tok.start[0] in doc_lines and tok.end[0] in doc_lines:  # docstring 整体
            continue  # 不计入语句
        if cur_start is None:  # 语句开始
            cur_start = tok.start[0]  # 记录起始物理行
        cur_end = tok.end[0]  # 持续推进结束物理行
    if cur_start is not None and cur_end is not None:  # 收尾语句
        logical.append((cur_start, cur_end))  # 收束
    for (ls, le) in logical:  # 逐语句判定
        span = range(ls, le + 1)  # 语句覆盖的物理行
        if any(i in doc_lines and ls == le for i in span):  # 单行 docstring 语句跳过
            continue  # 下一语句
        physical = [lines[i - 1] for i in span if 1 <= i <= len(lines)]  # 取物理行文本
        stripped = [ln.strip() for ln in physical]  # 去空白
        if stripped and stripped[0].startswith("@"):  # 装饰器子句（结构性代码，紧随的 def 行自带注释）
            continue  # 不计入
        if all((not ln) or ln.startswith("#") or i in doc_lines for ln, i in zip(stripped, span)):  # 全部为空/注释/docstring
            continue  # 纯注释块不计入
        total += 1  # 计入代码语句
        if not any("#" in ln for ln in physical):  # 任一物理行都无注释
            missing.append((str(path), ls, stripped[0]))  # 记录未注释语句
print(f"code_lines={total} uncommented={len(missing)}")  # 输出汇总
for path, idx, s in missing[:20]:  # 打印前 20 条未注释语句便于修复
    print(f"  {path}:{idx}: {s[:60]}")  # 位置与内容摘要
raise SystemExit(0 if not missing else 1)  # 有未注释语句时以非零退出（CI 门禁）
