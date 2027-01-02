"""晶体材料子包：晶格、晶体结构、CIF 读写、倒格子与粉末 XRD 近似模拟。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

import math  # 导入数学模块用于三角函数
import re  # 导入正则用于 CIF 数值解析

import numpy as np  # 导入 NumPy 数值内核

from ..core.exceptions import ValidationError  # 导入输入校验异常
from ..core.validate import as_array, as_float, require_positive  # 导入输入校验函数
from ..structure.formula import element_mass  # 导入元素摩尔质量查询

__all__ = ["Lattice", "Structure", "XRDResult", "xrd_pattern"]  # 公开导出列表


class Lattice:  # 晶格类（不可变）
    """三维晶格：六个晶格参数 a、b、c（Å）与 α、β、γ（度）。"""  # 类文档字符串

    __slots__ = ("a", "b", "c", "alpha", "beta", "gamma", "_matrix", "_reciprocal", "_recip_matrix")  # 限定字段集合

    def __init__(self, a, b, c, alpha=90.0, beta=90.0, gamma=90.0, _is_reciprocal=False):  # 构造晶格（_is_reciprocal 供内部递归切断）
        la = require_positive(a, "a")  # 校验晶格常数 a 为正
        lb = require_positive(b, "b")  # 校验晶格常数 b 为正
        lc = require_positive(c, "c")  # 校验晶格常数 c 为正
        angles = [as_float(x, name) * 1.0 for x, name in ((alpha, "alpha"), (beta, "beta"), (gamma, "gamma"))]  # 校验三个夹角为标量
        for name, ang in zip(("alpha", "beta", "gamma"), angles):  # 逐个检查角度范围
            if not 1.0 < ang < 179.0:  # 夹角必须在 (1°, 179°) 内以保证晶格非退化
                raise ValidationError(f"晶格夹角 {name} 必须在 1°~179° 之间，实际为 {ang}°")  # 抛出范围异常
        al, be, ga = (math.radians(x) for x in angles)  # 夹角转弧度
        cos_a, cos_b, cos_g = math.cos(al), math.cos(be), math.cos(ga)  # 计算三个余弦
        sin_g = math.sin(ga)  # 预存 γ 的正弦
        tri = 1.0 - cos_a**2 - cos_b**2 - cos_g**2 + 2.0 * cos_a * cos_b * cos_g  # 三斜体积因子
        if tri <= 1e-12:  # 因子非正说明晶格线性退化
            raise ValidationError(f"晶格参数线性退化（体积因子 {tri:.3e} ≤ 0），请检查夹角组合")  # 抛出退化异常
        object.__setattr__(self, "a", la)  # 写入 a
        object.__setattr__(self, "b", lb)  # 写入 b
        object.__setattr__(self, "c", lc)  # 写入 c
        object.__setattr__(self, "alpha", angles[0])  # 写入 α（度）
        object.__setattr__(self, "beta", angles[1])  # 写入 β（度）
        object.__setattr__(self, "gamma", angles[2])  # 写入 γ（度）
        va = np.array([la, 0.0, 0.0])  # 惯例：a 沿 x 轴
        vb = np.array([lb * cos_g, lb * sin_g, 0.0])  # b 在 xy 平面内与 a 成 γ 角
        cx = lc * cos_b  # c 的 x 分量
        cy = lc * (cos_a - cos_b * cos_g) / sin_g  # c 的 y 分量
        cz = math.sqrt(max(lc * lc - cx * cx - cy * cy, 0.0))  # c 的 z 分量（由体积因子保证非负）
        vc = np.array([cx, cy, cz])  # 组装 c 向量
        object.__setattr__(self, "_matrix", np.vstack([va, vb, vc]))  # 行向量即基矢的 3×3 矩阵
        if _is_reciprocal:  # 倒晶格自身不再构造二次倒晶格，切断递归
            object.__setattr__(self, "_reciprocal", None)  # 置空占位
            object.__setattr__(self, "_recip_matrix", np.linalg.inv(self._matrix.T))  # 同步倒格子矩阵
            return  # 提前结束构造
        inv = np.linalg.inv(self._matrix.T)  # 倒格子基矢 = (Aᵀ)⁻¹，行向量 b*_i 满足 a_i · b*_j = δᵢⱼ
        params = []  # 收集倒格子六个参数
        rows = []  # 收集倒格子基矢行
        for i in range(3):  # 逐行计算倒格子基矢长度
            length = float(np.linalg.norm(inv[i]))  # 倒格子基矢长度（1/Å）
            rows.append(inv[i])  # 记录基矢
            params.append(1.0 / length)  # 对应"倒晶格常数"
        angs = []  # 收集倒格子三个夹角
        for i, j in ((1, 2), (0, 2), (0, 1)):  # 依次为 α*、β*、γ*
            cos_ij = float(np.dot(rows[i], rows[j])) / (np.linalg.norm(rows[i]) * np.linalg.norm(rows[j]))  # 计算夹角余弦
            angs.append(math.degrees(math.acos(max(-1.0, min(1.0, cos_ij)))))  # 截断后转回度
        rec = Lattice(*params, alpha=angs[0], beta=angs[1], gamma=angs[2], _is_reciprocal=True)  # 构造倒晶格对象（不再递归）
        object.__setattr__(self, "_reciprocal", rec)  # 记录倒晶格
        object.__setattr__(self, "_recip_matrix", np.linalg.inv(self._matrix.T))  # 直接保存倒格子基矢矩阵（1/Å）

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("Lattice 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return (f"Lattice(a={self.a:.4f}, b={self.b:.4f}, c={self.c:.4f}, "  # 摘要长度
                f"alpha={self.alpha:.2f}, beta={self.beta:.2f}, gamma={self.gamma:.2f})")  # 摘要角度

    def __eq__(self, other):  # 数值相等判定
        if not isinstance(other, Lattice):  # 类型不同即不等
            return NotImplemented  # 交还 Python 处理
        return np.allclose(self.parameters, other.parameters, atol=1e-9)  # 六参数逐项近似比较

    @property
    def parameters(self) -> np.ndarray:  # 六参数一维数组
        """返回 (a, b, c, α, β, γ) 六个晶格参数组成的长度 6 数组。"""  # 属性文档字符串
        return np.array([self.a, self.b, self.c, self.alpha, self.beta, self.gamma])  # 组装数组

    @property
    def matrix(self) -> np.ndarray:  # 笛卡尔基矢矩阵
        """返回 3×3 基矢矩阵，第 i 行为晶格基矢 aᵢ 的笛卡尔坐标（Å）。"""  # 属性文档字符串
        return self._matrix.copy()  # 返回副本防止外部修改

    @property
    def volume(self) -> float:  # 晶胞体积
        """返回晶胞体积（Å³），等于基矢矩阵行列式的绝对值。"""  # 属性文档字符串
        return float(abs(np.linalg.det(self._matrix)))  # 行列式绝对值

    @property
    def reciprocal(self) -> "Lattice":  # 倒晶格
        """返回对应的倒晶格对象（长度单位 1/Å 的倒数晶格常数）。"""  # 属性文档字符串
        return self._reciprocal  # 返回构造期缓存的倒晶格

    def d_hkl(self, h, k, l) -> float:  # 晶面间距
        """计算米勒指数 (h, k, l) 晶面族的面间距 d（Å），等于 1/|G|。"""  # 方法文档字符串
        gvec = np.array([float(h), float(k), float(l)]) @ self._recip_matrix  # 倒格矢 G = h b₁* + k b₂* + l b₃*（1/Å）
        norm = float(np.linalg.norm(gvec))  # 倒格矢长度
        if norm <= 1e-15:  # 零倒格矢对应不存在的晶面
            raise ValidationError("米勒指数 (0,0,0) 不对应任何晶面")  # 抛出校验异常
        return 1.0 / norm  # 面间距取倒数

    @classmethod
    def cubic(cls, a) -> "Lattice":  # 立方晶格快捷构造
        """构造等轴立方晶格 a = b = c，α = β = γ = 90°。"""  # 类方法文档字符串
        return cls(a, a, a)  # 直接转发

    @classmethod
    def tetragonal(cls, a, c) -> "Lattice":  # 四方晶格快捷构造
        """构造四方晶格 a = b ≠ c，α = β = γ = 90°。"""  # 类方法文档字符串
        return cls(a, a, c)  # 直接转发

    @classmethod
    def orthorhombic(cls, a, b, c) -> "Lattice":  # 正交晶格快捷构造
        """构造正交晶格 a ≠ b ≠ c，α = β = γ = 90°。"""  # 类方法文档字符串
        return cls(a, b, c)  # 直接转发

    @classmethod
    def hexagonal(cls, a, c) -> "Lattice":  # 六方晶格快捷构造
        """构造六方晶格 a = b ≠ c，α = β = 90°，γ = 120°。"""  # 类方法文档字符串
        return cls(a, a, c, gamma=120.0)  # 直接转发

    @classmethod
    def from_parameters(cls, parameters) -> "Lattice":  # 从六参数构造
        """从长度 6 的 (a, b, c, α, β, γ) 序列构造晶格。"""  # 类方法文档字符串
        arr = as_array(parameters, "parameters", ndim=1)  # 校验为一维有限数组
        if arr.size != 6:  # 必须恰有六个分量
            raise ValidationError(f"晶格参数必须为 6 个分量，实际为 {arr.size} 个")  # 抛出形状异常
        return cls(*arr[:3], alpha=arr[3], beta=arr[4], gamma=arr[5])  # 转发构造


_CIF_CELL_TAGS = (  # CIF 晶胞标签与 Lattice 参数的对应表
    ("_cell_length_a", "a"), ("_cell_length_b", "b"), ("_cell_length_c", "c"),  # 三个长度
    ("_cell_angle_alpha", "alpha"), ("_cell_angle_beta", "beta"), ("_cell_angle_gamma", "gamma"),  # 三个角度
)  # 对应表结束


def _tokenize_cif_line(line: str):  # CIF 行分词
    """把一行 CIF 文本切分为词元，支持单双引号包裹的含空格词元。"""  # 函数文档字符串
    tokens, cur, quote = [], "", None  # 初始化词元表、当前缓冲与引号状态
    for ch in line:  # 逐字符扫描
        if quote:  # 处于引号内
            if ch == quote:  # 遇到闭引号
                tokens.append(cur)  # 缓冲整体成词
                cur, quote = "", None  # 重置缓冲与引号
            else:  # 引号内其他字符
                cur += ch  # 继续累积
        elif ch in "'\"":  # 遇到开引号
            quote = ch  # 记录引号类型
        elif ch.isspace() or ch == "#":  # 空白或注释起始
            if cur:  # 缓冲非空则成词
                tokens.append(cur)  # 收词
                cur = ""  # 清空缓冲
            if ch == "#":  # 注释到行尾
                break  # 直接结束扫描
        else:  # 普通字符
            cur += ch  # 累积
    if cur:  # 收尾缓冲
        tokens.append(cur)  # 收最后一个词
    return tokens  # 返回词元表


class Structure:  # 晶体结构类（不可变）
    """晶体结构：晶格 + 物种列表 + 分数坐标，支持 CIF 读写、近邻与密度计算。"""  # 类文档字符串

    __slots__ = ("lattice", "species", "frac_coords")  # 限定字段集合

    def __init__(self, lattice, species, frac_coords):  # 构造晶体结构
        if not isinstance(lattice, Lattice):  # 晶格必须是 Lattice 实例
            raise ValidationError(f"lattice 必须为 Lattice 对象，实际为 {type(lattice).__name__}")  # 抛出类型异常
        if not isinstance(species, (list, tuple)) or len(species) == 0:  # 物种必须为非空序列
            raise ValidationError("species 必须为非空的元素符号列表")  # 抛出内容异常
        coords = np.asarray(frac_coords, dtype=np.float64)  # 转换分数坐标数组
        if coords.ndim != 2 or coords.shape[1] != 3:  # 必须是 n×3 形状
            raise ValidationError(f"frac_coords 必须为 n×3 数组，实际形状 {coords.shape}")  # 抛出形状异常
        if coords.shape[0] != len(species):  # 位点数与物种数必须一致
            raise ValidationError(f"species 数量 ({len(species)}) 与 frac_coords 行数 ({coords.shape[0]}) 不一致")  # 抛出一致性异常
        if not np.all(np.isfinite(coords)):  # 分数坐标必须有限
            raise ValidationError("frac_coords 包含 NaN 或无穷大")  # 抛出有限性异常
        for sym in species:  # 逐个校验元素符号合法
            try:  # 尝试查询摩尔质量
                element_mass(str(sym))  # 查询以验证符号
            except Exception as exc:  # 查询失败说明符号非法
                raise ValidationError(f"未知元素符号: {sym!r}") from exc  # 抛出校验异常
        object.__setattr__(self, "lattice", lattice)  # 写入晶格
        object.__setattr__(self, "species", tuple(str(s) for s in species))  # 写入物种元组
        object.__setattr__(self, "frac_coords", np.mod(coords, 1.0))  # 折叠到 [0,1) 周期区间

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("Structure 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return f"Structure({len(self.species)} sites, volume={self.volume:.2f} Å³)"  # 摘要输出

    def __len__(self) -> int:  # 位点数
        """返回结构中的原子位点数。"""  # 方法文档字符串
        return len(self.species)  # 物种元组长度

    @property
    def volume(self) -> float:  # 晶胞体积
        """返回晶胞体积（Å³）。"""  # 属性文档字符串
        return self.lattice.volume  # 委托晶格

    @property
    def density(self) -> float:  # 理论密度
        """返回理论密度（g/cm³），由总摩尔质量除以晶胞体积换算。"""  # 属性文档字符串
        total_mass = sum(element_mass(s) for s in self.species)  # 晶胞总摩尔质量（g/mol）
        volume_cm3 = self.volume * 1e-24  # Å³ 转 cm³（1 Å = 1e-8 cm）
        avogadro = 6.02214076e23  # 阿伏伽德罗常数（1/mol）
        return total_mass / (volume_cm3 * avogadro)  # 密度 = M / (V·N_A)

    @property
    def cart_coords(self) -> np.ndarray:  # 笛卡尔坐标
        """返回 n×3 笛卡尔坐标数组（Å），由分数坐标经基矢矩阵变换得到。"""  # 属性文档字符串
        return self.frac_coords @ self.lattice.matrix  # 分数坐标乘基矢矩阵

    def distance(self, i, j) -> float:  # 最小镜像距离
        """计算位点 i 与 j 之间的最小镜像距离（Å），自动考虑周期性。"""  # 方法文档字符串
        n = len(self.species)  # 位点数
        for idx in (i, j):  # 校验索引范围
            if not (0 <= int(idx) < n):  # 越界即非法
                raise ValidationError(f"位点索引 {idx} 超出范围 [0, {n})")  # 抛出范围异常
        df = self.frac_coords[int(i)] - self.frac_coords[int(j)]  # 分数坐标差
        df = df - np.round(df)  # 折叠到 [-0.5, 0.5) 实现最小镜像
        return float(np.linalg.norm(df @ self.lattice.matrix))  # 转笛卡尔后取长度

    def neighbors(self, center, radius) -> list:  # 近邻查询
        """返回 center 位点半径 radius（Å）内的近邻列表，元素为 (索引, 元素符号, 距离)。"""  # 方法文档字符串
        idx = int(as_float(center, "center"))  # 中心位点索引
        r = require_positive(radius, "radius")  # 截断半径为正
        n = len(self.species)  # 位点数
        if not (0 <= idx < n):  # 校验索引范围
            raise ValidationError(f"位点索引 {idx} 超出范围 [0, {n})")  # 抛出范围异常
        out = []  # 收集近邻
        for j in range(n):  # 遍历所有位点
            if j == idx:  # 跳过自身
                continue  # 继续下一个
            d = self.distance(idx, j)  # 最小镜像距离
            if d <= r:  # 在截断半径内
                out.append((j, self.species[j], d))  # 记录 (索引, 符号, 距离)
        out.sort(key=lambda t: t[2])  # 按距离升序
        return out  # 返回近邻列表

    def composition(self) -> dict:  # 化学计量组成
        """返回元素符号到数量的字典，按元素符号排序。"""  # 方法文档字符串
        from collections import Counter  # 局部导入计数器
        return dict(sorted(Counter(self.species).items()))  # 计数并排序

    def formula(self) -> str:  # 化学式字符串
        """返回简约后的化学式字符串，如 MgO、H2O。"""  # 方法文档字符串
        comp = self.composition()  # 元素计数
        from math import gcd  # 局部导入最大公约数
        g = 0  # 初始化公约数
        for v in comp.values():  # 遍历数量
            g = gcd(g, int(v))  # 累积最大公约数
        g = g or 1  # 防御零
        parts = []  # 收集化学式片段
        for sym, cnt in comp.items():  # 逐元素
            n = int(cnt) // g  # 约分后的数量
            parts.append(sym if n == 1 else f"{sym}{n}")  # 数量为 1 省略数字
        return "".join(parts)  # 拼接化学式

    def to(self, filename) -> None:  # 导出晶体文件
        """把结构写入 CIF 文件（P1 设置，仅支持分数坐标位点）。"""  # 方法文档字符串
        path = str(filename)  # 统一路径类型
        if not path.lower().endswith(".cif"):  # 当前仅支持 CIF 格式
            raise ValidationError(f"仅支持 .cif 格式导出，实际为 {path!r}")  # 抛出格式异常
        lat = self.lattice  # 取晶格
        lines = [  # 组装 CIF 文本行
            "data_pylab_structure",  # 数据块头
            f"_cell_length_a {lat.a:.8f}",  # 晶胞 a
            f"_cell_length_b {lat.b:.8f}",  # 晶胞 b
            f"_cell_length_c {lat.c:.8f}",  # 晶胞 c
            f"_cell_angle_alpha {lat.alpha:.8f}",  # 夹角 α
            f"_cell_angle_beta {lat.beta:.8f}",  # 夹角 β
            f"_cell_angle_gamma {lat.gamma:.8f}",  # 夹角 γ
            "_symmetry_space_group_name_H-M 'P 1'",  # 空间群 P1
            "_symmetry_Int_Tables_number 1",  # 空间群编号
            "loop_",  # 位点循环开始
            "_atom_site_label",  # 位点标签列
            "_atom_site_type_symbol",  # 元素符号列
            "_atom_site_fract_x",  # 分数 x 列
            "_atom_site_fract_y",  # 分数 y 列
            "_atom_site_fract_z",  # 分数 z 列
        ]  # 文件头结束
        counts: dict = {}  # 元素计数用于生成标签
        for sym, (x, y, z) in zip(self.species, self.frac_coords):  # 逐位点
            counts[sym] = counts.get(sym, 0) + 1  # 计数递增
            label = f"{sym}{counts[sym]}"  # 生成如 Mg1、O2 的标签
            lines.append(f"{label} {sym} {x:.8f} {y:.8f} {z:.8f}")  # 追加位点行
        with open(path, "w", encoding="utf-8") as fh:  # 打开输出文件
            fh.write("\n".join(lines) + "\n")  # 写入全部文本

    @classmethod
    def from_file(cls, filename) -> "Structure":  # 从晶体文件读取
        """从 CIF 文件解析晶体结构（支持 P1 与单 loop_ 位点表）。"""  # 类方法文档字符串
        path = str(filename)  # 统一路径类型
        try:  # 尝试读取文件
            with open(path, "r", encoding="utf-8", errors="replace") as fh:  # 打开输入文件
                text = fh.read()  # 读入全部文本
        except OSError as exc:  # 文件不可读
            raise ValidationError(f"无法读取 CIF 文件: {path}") from exc  # 抛出校验异常
        cell_vals: dict = {}  # 晶胞参数缓存
        atom_headers: list = []  # 位点表列名
        atom_rows: list = []  # 位点表数据行
        in_loop = False  # 是否处于 loop_ 块
        header_done = False  # 位点表列名是否读取完毕
        for raw in text.splitlines():  # 逐行解析
            tokens = _tokenize_cif_line(raw)  # 分词（自动去注释）
            if not tokens:  # 空行跳过
                continue  # 继续
            head = tokens[0]  # 行首词元
            if head == "loop_":  # 进入循环块
                in_loop, header_done = True, False  # 重置状态
                atom_headers = []  # 清空列名
                continue  # 继续
            if head.startswith("_"):  # 数据项标签行
                if in_loop and not header_done:  # 循环块内的列名
                    atom_headers.append(head)  # 记录列名
                elif len(tokens) >= 2 and head in dict(_CIF_CELL_TAGS):  # 晶胞标签赋值
                    cell_vals[dict(_CIF_CELL_TAGS)[head]] = float(tokens[1])  # 记录数值
                continue  # 继续
            if in_loop and header_done is False and atom_headers and not head.startswith("_"):  # 首个数据行出现
                header_done = True  # 列名结束
            if header_done and atom_headers:  # 数据行
                atom_rows.append(tokens)  # 记录数据行
        if len(cell_vals) != 6:  # 六个晶胞参数必须齐全
            missing = [k for _, k in _CIF_CELL_TAGS if k not in cell_vals]  # 找缺失项
            raise ValidationError(f"CIF 缺少晶胞参数: {missing}")  # 抛出校验异常
        lat = Lattice.from_parameters([cell_vals["a"], cell_vals["b"], cell_vals["c"],  # 三个长度
                                       cell_vals["alpha"], cell_vals["beta"], cell_vals["gamma"]])  # 三个角度
        need = {"_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z"}  # 必需列
        if not need.issubset(atom_headers):  # 缺少分数坐标列
            raise ValidationError(f"CIF 位点表缺少必需列: {sorted(need - set(atom_headers))}")  # 抛出校验异常
        i_sym = atom_headers.index("_atom_site_type_symbol") if "_atom_site_type_symbol" in atom_headers else None  # 元素符号列位置（可选）
        i_lab = atom_headers.index("_atom_site_label") if "_atom_site_label" in atom_headers else None  # 标签列位置（可选）
        ix, iy, iz = (atom_headers.index(t) for t in ("_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z"))  # 坐标列位置
        species, coords = [], []  # 收集物种与坐标
        for row in atom_rows:  # 逐数据行
            if len(row) < len(atom_headers):  # 列数不足的行跳过
                continue  # 继续
            if i_sym is not None:  # 有元素符号列
                sym = re.sub(r"[0-9+-]+$", "", row[i_sym])  # 去除氧化态后缀如 Fe3+
            elif i_lab is not None:  # 退化为从标签提取
                sym = re.sub(r"[0-9+-]+$", "", row[i_lab])  # 去除数字后缀
            else:  # 两者皆无
                raise ValidationError("CIF 位点表缺少 _atom_site_type_symbol 与 _atom_site_label 列")  # 抛出校验异常
            species.append(sym)  # 记录元素
            coords.append([float(row[ix]), float(row[iy]), float(row[iz])])  # 记录分数坐标
        if not species:  # 未解析到任何位点
            raise ValidationError("CIF 未包含任何原子位点数据")  # 抛出校验异常
        return cls(lat, species, np.array(coords))  # 构造结构对象


class XRDResult:  # XRD 模拟结果类（不可变）
    """粉末 XRD 近似模拟结果：2θ 角、相对强度与对应晶面指数。"""  # 类文档字符串

    __slots__ = ("two_theta", "intensity", "hkl")  # 限定字段集合

    def __init__(self, two_theta, intensity, hkl):  # 构造结果对象
        tt = as_array(two_theta, "two_theta", ndim=1)  # 校验 2θ 数组
        it = as_array(intensity, "intensity", ndim=1)  # 校验强度数组
        if tt.size != it.size or tt.size == 0:  # 形状必须一致且非空
            raise ValidationError(f"two_theta 与 intensity 尺寸不一致 ({tt.size} vs {it.size})")  # 抛出形状异常
        if it.min() < 0.0 or it.max() <= 0.0:  # 强度须非负且存在正峰
            raise ValidationError("intensity 必须非负且至少有一个正峰")  # 抛出数值异常
        if len(hkl) != tt.size:  # 晶面指数数量必须一致
            raise ValidationError(f"hkl 数量 ({len(hkl)}) 与峰数 ({tt.size}) 不一致")  # 抛出一致性异常
        object.__setattr__(self, "two_theta", tt)  # 写入 2θ
        object.__setattr__(self, "intensity", it / it.max() * 100.0)  # 归一化到 0~100
        object.__setattr__(self, "hkl", tuple(tuple(int(v) for v in t) for t in hkl))  # 写入晶面指数元组

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("XRDResult 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return f"XRDResult(n_peaks={self.two_theta.size})"  # 摘要输出

    def __len__(self) -> int:  # 峰数
        """返回衍射峰数量。"""  # 方法文档字符串
        return self.two_theta.size  # 2θ 数组长度

    def peak_table(self) -> list:  # 峰表
        """返回按强度降序的峰表 [(2θ, 强度, (h,k,l)), ...]。"""  # 方法文档字符串
        order = np.argsort(-self.intensity)  # 强度降序索引
        return [(float(self.two_theta[i]), float(self.intensity[i]), self.hkl[i]) for i in order]  # 组装表


def xrd_pattern(structure, wavelength="CuKa", two_theta_range=(10.0, 90.0)) -> XRDResult:  # 粉末 XRD 近似模拟
    """模拟粉末 XRD 图谱：位置精确（Bragg 条件），强度按结构因子 |F|² 近似。

    散射因子按原子序数简化（f ≈ Z），未含 Debye-Waller 与择优取向修正，
    适用于峰位判定与教学演示，不宜用于定量精修。

    参数:
        structure: Structure 晶体结构对象
        wavelength: X 射线波长，字符串 "CuKa"（1.5406 Å）或正数（Å）
        two_theta_range: 扫描的 2θ 角范围（度），如 (10, 90)
    """  # 函数文档字符串
    if not isinstance(structure, Structure):  # 校验结构类型
        raise ValidationError(f"structure 必须为 Structure 对象，实际为 {type(structure).__name__}")  # 抛出类型异常
    if isinstance(wavelength, str):  # 字符串波长按特征线查表
        known = {"CuKa": 1.5406, "CuKα": 1.5406, "MoKa": 0.7107, "CoKa": 1.7890, "FeKa": 1.9360}  # 常见特征线表
        key = wavelength.strip()  # 去空白
        if key not in known:  # 未知特征线
            raise ValidationError(f"未知波长名称 {wavelength!r}，可选 {sorted(set(known))} 或直接给正数")  # 抛出校验异常
        lam = known[key]  # 查表得波长
    else:  # 数值波长直接校验
        lam = require_positive(wavelength, "wavelength")  # 校验为正
    lo = as_float(two_theta_range[0], "two_theta_range[0]")  # 下界
    hi = as_float(two_theta_range[1], "two_theta_range[1]")  # 上界
    if not 0.0 < lo < hi <= 180.0:  # 范围必须落在 (0°, 180°] 内且递增
        raise ValidationError(f"two_theta_range 必须满足 0 < lo < hi ≤ 180，实际为 ({lo}, {hi})")  # 抛出范围异常
    hmax = int(math.ceil(2.0 * np.max(np.linalg.norm(structure.lattice.matrix, axis=1)) / lam)) + 1  # 由 d ≥ λ/2 反推的指数上限
    peaks: dict = {}  # 2θ(保留 4 位) → 累积强度，合并简并晶面
    hkl_rep: dict = {}  # 桶键 → 代表晶面指数（取字典序最大的正指数形式，如 (2,0,0)）
    frac = structure.frac_coords  # 分数坐标数组
    zs = np.array([_atomic_number(s) for s in structure.species], dtype=np.float64)  # 近似散射因子（按原子序数）
    for h in range(-hmax, hmax + 1):  # 遍历 h
        for k in range(-hmax, hmax + 1):  # 遍历 k
            for l in range(-hmax, hmax + 1):  # 遍历 l
                if h == 0 and k == 0 and l == 0:  # (0,0,0) 不衍射
                    continue  # 跳过
                d = structure.lattice.d_hkl(h, k, l)  # 晶面间距
                s = lam / (2.0 * d)  # Bragg 条件 sinθ = λ/2d
                if s > 1.0:  # 不满足衍射条件
                    continue  # 跳过
                two_theta = math.degrees(2.0 * math.asin(s))  # 衍射角 2θ
                if not lo <= two_theta <= hi:  # 超出扫描范围
                    continue  # 跳过
                f_real = float(np.sum(zs * np.cos(2.0 * math.pi * (h * frac[:, 0] + k * frac[:, 1] + l * frac[:, 2]))))  # 结构因子实部
                f_imag = float(np.sum(zs * np.sin(2.0 * math.pi * (h * frac[:, 0] + k * frac[:, 1] + l * frac[:, 2]))))  # 结构因子虚部
                sin_t, cos_t = s, math.sqrt(max(1.0 - s * s, 0.0))  # sinθ 与 cosθ
                lp = (1.0 + math.cos(math.radians(two_theta)) ** 2) / max(sin_t * sin_t * cos_t, 1e-12)  # Lorentz-偏振因子
                inten = (f_real * f_real + f_imag * f_imag) * lp  # |F|²·LP 粉末积分强度
                key = round(two_theta, 4)  # 简并合并键
                if key not in peaks:  # 新峰桶
                    peaks[key] = 0.0  # 初始化强度
                    hkl_rep[key] = (h, k, l)  # 初始代表晶面
                peaks[key] += inten  # 累积强度
                hkl_rep[key] = max(hkl_rep[key], (h, k, l))  # 代表晶面取正指数优先的规范形式
        # 结束 l 循环
    keys = sorted(peaks)  # 按 2θ 升序
    inten = np.array([peaks[k] for k in keys])  # 强度数组
    floor = inten.max() * 1e-3 if inten.size else 0.0  # 0.1% 峰值以下的噪声峰剔除
    keep = [i for i, v in enumerate(inten) if v > floor]  # 保留显著峰
    if not keep:  # 范围内无衍射峰
        raise ValidationError("给定 2θ 范围内没有满足 Bragg 条件的衍射峰，请扩大范围或检查波长")  # 抛出校验异常
    tt = np.array([keys[i] for i in keep])  # 保留峰的 2θ
    ii = inten[keep]  # 保留峰的强度
    hh = [hkl_rep[keys[i]] for i in keep]  # 保留峰的代表晶面（与排序后的键对齐）
    return XRDResult(tt, ii, hh)  # 构造结果对象


_Z_TABLE = {  # 常见元素原子序数表（覆盖轻元素与过渡金属主干）
    "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Ne": 10,  # 前两周期
    "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ar": 18, "K": 19, "Ca": 20,  # 第三周期及碱土
    "Ti": 22, "V": 23, "Cr": 24, "Mn": 25, "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30,  # 第四周期过渡金属
    "Ga": 31, "Ge": 32, "As": 33, "Se": 34, "Br": 35, "Sr": 38, "Zr": 40, "Nb": 41, "Mo": 42,  # 后第四周期
    "Ag": 47, "Cd": 48, "Sn": 50, "Ba": 56, "W": 74, "Pt": 78, "Au": 79, "Pb": 82,  # 重元素主干
}  # 原子序数表结束


def _atomic_number(symbol: str) -> int:  # 查询原子序数
    """把元素符号转为原子序数；未知符号按 10（Ne）近似以保持健壮性。"""  # 函数文档字符串
    return _Z_TABLE.get(symbol, 10)  # 查表缺失时退化为 10
