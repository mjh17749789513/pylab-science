"""示例脚本可移植性回归测试：禁止硬编码绝对路径，并验证全部脚本可编译。"""  # 模块文档字符串

import py_compile  # 导入字节码编译模块用于语法检查
from pathlib import Path  # 导入路径类

import pytest  # 导入 pytest 测试框架

__all__ = []  # 测试模块无公开导出

EXAMPLES_DIR = Path(__file__).resolve().parents[1] / "examples"  # 示例脚本目录（源码根下 examples/）
FORBIDDEN_PATTERNS = ('"/workspace/', "'/workspace/", '"/tmp/', "'/tmp/")  # 禁止出现的硬编码绝对路径前缀


@pytest.mark.parametrize("script", sorted(EXAMPLES_DIR.glob("*.py")), ids=lambda path: path.name)  # 逐脚本参数化
def test_example_script_is_portable(script: Path, tmp_path: Path):  # 检查单个示例脚本
    """每个示例脚本都不得硬编码 Linux 绝对路径，且应能通过编译。"""  # 函数文档字符串
    source = script.read_text(encoding="utf-8")  # 读取脚本源码
    for pattern in FORBIDDEN_PATTERNS:  # 遍历禁用前缀
        assert pattern not in source, f"{script.name} 仍含硬编码绝对路径 {pattern}"  # 发现硬编码立即失败
    py_compile.compile(str(script), cfile=str(tmp_path / f"{script.stem}.pyc"), doraise=True)  # 编译到临时目录校验语法


def test_examples_directory_is_covered():  # 防止示例脚本被遗漏
    """确认至少存在五个示例脚本，避免参数化收集为空导致假通过。"""  # 函数文档字符串
    assert len(list(EXAMPLES_DIR.glob("*.py"))) >= 5  # 至少包含 demo、三份研究与产物集成脚本
