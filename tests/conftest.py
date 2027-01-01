"""pytest 全局配置：使用无界面 Agg 后端避免测试期间弹出窗口。"""  # 模块文档字符串

import matplotlib  # 导入 Matplotlib 用于设置后端

matplotlib.use("Agg")  # 强制使用无界面渲染后端
