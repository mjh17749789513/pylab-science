"""命令行工具：依赖自检、内置数据概览与版本查询。"""  # 模块文档字符串

import argparse  # 导入命令行参数解析器

from . import __version__  # 导入包版本号
from .core.registry import available_backends  # 导入后端状态查询
from .data.reference import ANTOINE_COEFFICIENTS, ELEMENTS, IR_GROUPS, STANDARD_THERMO  # 导入内置数据集

__all__ = ["main"]  # 公开导出列表


def main(argv=None) -> int:  # 命令行入口函数
    """解析子命令并输出后端、内置数据或版本信息。"""  # 函数文档字符串
    parser = argparse.ArgumentParser(prog="pylab-check", description="pylab 环境与依赖自检工具")  # 创建参数解析器
    sub = parser.add_subparsers(dest="command", required=True)  # 创建必需子命令解析器
    sub.add_parser("backends", help="列出可选后端可用状态")  # 注册 backends 子命令
    sub.add_parser("data", help="列出内置参考数据集规模")  # 注册 data 子命令
    sub.add_parser("version", help="显示 pylab 版本")  # 注册 version 子命令
    args = parser.parse_args(argv)  # 解析命令行参数
    if args.command == "backends":  # 处理后端状态查询
        for name, status in available_backends().items():  # 遍历后端状态
            flag = "OK" if status.available else "MISSING"  # 格式化可用标记
            print(f"{name:15s} {flag:8s} extra={status.extra}")  # 打印后端行
    elif args.command == "data":  # 处理内置数据概览
        print(f"elements: {len(ELEMENTS)}")  # 打印元素数量
        print(f"antoine: {len(ANTOINE_COEFFICIENTS)}")  # 打印 Antoine 物质数量
        print(f"thermo: {len(STANDARD_THERMO)}")  # 打印热化学物种数量
        print(f"ir_groups: {len(IR_GROUPS)}")  # 打印红外基团数量
    elif args.command == "version":  # 处理版本查询
        print(__version__)  # 打印版本号
    return 0  # 返回成功退出码
