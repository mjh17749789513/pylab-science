"""结构生物学子包：PDB 文件解析、原子选择、结构叠合与分子动力学轨迹分析。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

import os  # 导入路径判断

import numpy as np  # 导入 NumPy 数值内核

from ..core.exceptions import ValidationError  # 导入输入校验异常
from ..core.validate import as_array  # 导入输入校验函数
from ..structure.geometry import kabsch_align, radius_of_gyration, rmsd  # 导入分子几何复用接口

__all__ = [  # 公开导出列表
    "Atom", "PDBStructure", "parse_pdb",  # PDB 解析
    "Trajectory", "parse_trajectory",  # 轨迹
    "superpose_rmsd", "rmsd_series", "radius_of_gyration_series",  # 轨迹分析
]  # 导出列表结束


class Atom:  # 原子记录类（不可变）
    """PDB 原子记录：名称、残基、链、坐标、占据率与 B 因子。"""  # 类文档字符串

    __slots__ = ("record", "serial", "name", "resname", "chain", "resid", "element", "coords", "occupancy", "bfactor")  # 限定字段集合

    def __init__(self, record, serial, name, resname, chain, resid, element, coords, occupancy, bfactor):  # 构造原子
        arr = np.asarray(coords, dtype=np.float64)  # 坐标数组化
        if arr.shape != (3,):  # 必须为三维坐标
            raise ValidationError(f"coords 必须为长度 3 数组，实际形状 {arr.shape}")  # 抛出形状异常
        if not np.all(np.isfinite(arr)):  # 坐标必须有限
            raise ValidationError("原子坐标包含 NaN 或无穷大")  # 抛出有限性异常
        object.__setattr__(self, "record", str(record))  # 记录类型 ATOM/HETATM
        object.__setattr__(self, "serial", int(serial))  # 原子序号
        object.__setattr__(self, "name", str(name))  # 原子名
        object.__setattr__(self, "resname", str(resname))  # 残基名
        object.__setattr__(self, "chain", str(chain))  # 链标识
        object.__setattr__(self, "resid", int(resid))  # 残基编号
        object.__setattr__(self, "element", str(element))  # 元素符号
        object.__setattr__(self, "coords", arr)  # 笛卡尔坐标（Å）
        object.__setattr__(self, "occupancy", float(occupancy))  # 占据率
        object.__setattr__(self, "bfactor", float(bfactor))  # B 因子

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("Atom 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return (f"Atom({self.name}, {self.resname}{self.resid}{self.chain}, "  # 摘要原子身份
                f"coords=({self.coords[0]:.2f}, {self.coords[1]:.2f}, {self.coords[2]:.2f}))")  # 摘要坐标


class PDBStructure:  # PDB 结构类（不可变）
    """解析后的 PDB 结构：原子列表与常用选择、几何查询。"""  # 类文档字符串

    __slots__ = ("atoms",)  # 限定字段集合

    def __init__(self, atoms):  # 构造结构
        if not isinstance(atoms, (list, tuple)) or not atoms:  # 原子列表非空
            raise ValidationError("atoms 必须为非空的 Atom 列表")  # 抛出内容异常
        for a in atoms:  # 类型校验
            if not isinstance(a, Atom):  # 必须为 Atom 实例
                raise ValidationError(f"atoms 中存在非 Atom 元素: {type(a).__name__}")  # 抛出类型异常
        object.__setattr__(self, "atoms", tuple(atoms))  # 固化为元组

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("PDBStructure 为不可变对象")  # 抛出属性异常

    def __len__(self) -> int:  # 原子数
        """返回结构中的原子数量。"""  # 方法文档字符串
        return len(self.atoms)  # 原子元组长度

    def __repr__(self) -> str:  # 开发者友好表示
        n_res = len(self.residues())  # 残基数
        return f"PDBStructure({len(self.atoms)} atoms, {n_res} residues)"  # 摘要输出

    @property
    def coords(self) -> np.ndarray:  # 全部坐标
        """返回 n×3 原子坐标矩阵（Å）。"""  # 属性文档字符串
        return np.vstack([a.coords for a in self.atoms])  # 堆叠坐标

    def residues(self) -> list:  # 残基列表
        """返回按出现顺序排列的唯一残基标识 [(chain, resid, resname), ...]。"""  # 方法文档字符串
        seen, out = set(), []  # 去重集合与输出
        for a in self.atoms:  # 遍历原子
            key = (a.chain, a.resid, a.resname)  # 残基键
            if key not in seen:  # 首次出现
                seen.add(key)  # 标记
                out.append(key)  # 记录
        return out  # 返回残基列表

    def select(self, chain=None, resname=None, resid=None, element=None, name=None) -> list:  # 原子选择
        """按链/残基名/残基号/元素/原子名筛选原子，返回 Atom 列表。"""  # 方法文档字符串
        out = []  # 收集结果
        for a in self.atoms:  # 遍历原子
            if chain is not None and a.chain != str(chain):  # 链过滤
                continue  # 跳过
            if resname is not None and a.resname != str(resname):  # 残基名过滤
                continue  # 跳过
            if resid is not None and a.resid != int(resid):  # 残基号过滤
                continue  # 跳过
            if element is not None and a.element.upper() != str(element).upper():  # 元素过滤（大小写不敏感）
                continue  # 跳过
            if name is not None and a.name != str(name):  # 原子名过滤
                continue  # 跳过
            out.append(a)  # 收集
        if not out:  # 无匹配原子给出可诊断错误
            crit = f"chain={chain}, resname={resname}, resid={resid}, element={element}, name={name}"  # 汇总条件
            raise ValidationError(f"select 无匹配原子（条件: {crit}）")  # 抛出校验异常
        return out  # 返回匹配列表

    def ca_coords(self, chain=None) -> np.ndarray:  # Cα 坐标
        """返回 Cα 原子坐标矩阵（Å），可按链过滤；用于主链叠合。"""  # 方法文档字符串
        atoms = self.select(name="CA") if chain is None else self.select(chain=chain, name="CA")  # 选择 Cα
        return np.vstack([a.coords for a in atoms])  # 堆叠坐标

    def distance(self, i, j) -> float:  # 原子间距
        """返回第 i 与第 j 个原子（按结构内顺序）之间的欧氏距离（Å）。"""  # 方法文档字符串
        n = len(self.atoms)  # 原子数
        for idx in (i, j):  # 范围校验
            if not (0 <= int(idx) < n):  # 越界
                raise ValidationError(f"原子索引 {idx} 超出范围 [0, {n})")  # 抛出范围异常
        return float(np.linalg.norm(self.atoms[int(i)].coords - self.atoms[int(j)].coords))  # 欧氏距离

    def contacts(self, cutoff=8.0, chains=("A", "B")) -> list:  # 界面接触
        """返回两条链之间距离小于 cutoff（Å）的原子对列表 [(atomA, atomB, d), ...]。"""  # 方法文档字符串
        r = float(cutoff)  # 截断距离
        if r <= 0.0:  # 截断必须为正
            raise ValidationError("cutoff 必须为正数")  # 抛出校验异常
        ca, cb = [], []  # 两条链的原子表
        for a in self.atoms:  # 分链
            if a.chain == str(chains[0]):  # 第一条链
                ca.append(a)  # 收集
            elif a.chain == str(chains[1]):  # 第二条链
                cb.append(a)  # 收集
        if not ca or not cb:  # 任一链缺失
            raise ValidationError(f"链 {chains[0]} 或 {chains[1]} 没有原子，无法计算界面接触")  # 抛出校验异常
        pa = np.vstack([x.coords for x in ca])  # 链 A 坐标
        pb = np.vstack([x.coords for x in cb])  # 链 B 坐标
        dist = np.linalg.norm(pa[:, None, :] - pb[None, :, :], axis=2)  # 全对距离矩阵
        ii, jj = np.where(dist <= r)  # 满足截断的原子对
        return [(ca[int(i)], cb[int(j)], float(dist[i, j])) for i, j in zip(ii, jj)]  # 返回接触对


def _parse_atom_line(line: str) -> Atom | None:  # 解析单行原子记录
    """按 PDB 列格式解析 ATOM/HETATM 行，非原子记录返回 None。"""  # 函数文档字符串
    record = line[:6].strip()  # 记录类型列 1-6
    if record not in ("ATOM", "HETATM"):  # 非原子记录
        return None  # 返回空
    def _num(seg, default):  # 列段转数字
        """把定宽列段转为浮点数，空白或非法时返回默认值。"""  # 嵌套函数文档
        seg = seg.strip()  # 去空白
        if not seg:  # 空段
            return default  # 默认值
        try:  # 尝试转换
            return float(seg)  # 转换
        except ValueError:  # 非法
            return default  # 默认值
    serial = int(_num(line[6:11], 0))  # 原子序号列 7-11
    name = line[12:16].strip()  # 原子名列 13-16
    altloc = line[16].strip()  # 备择位置列 17
    resname = line[17:20].strip()  # 残基名列 18-20
    chain = line[21].strip() or "A"  # 链标识列 22（缺省归 A）
    resid = int(_num(line[22:26], 0))  # 残基编号列 23-26
    x = _num(line[30:38], float("nan"))  # x 坐标列 31-38
    y = _num(line[38:46], float("nan"))  # y 坐标列 39-46
    z = _num(line[46:54], float("nan"))  # z 坐标列 47-54
    if not (np.isfinite(x) and np.isfinite(y) and np.isfinite(z)):  # 坐标缺失即记录损坏
        raise ValidationError(f"PDB 行坐标缺失或非法: {line.rstrip()[:54]!r}")  # 抛出校验异常
    element = line[76:78].strip()  # 元素列 77-78
    if not element:  # 旧文件可能缺元素列
        alpha = "".join(ch for ch in name if ch.isalpha())  # 提取原子名中的字母
        element = alpha if len(alpha) <= 1 else (alpha if len(alpha) >= 2 and alpha[1].islower() else alpha[:1])  # 双字母元素如 Cl/Fe 保留两位，否则取一位
    occupancy = _num(line[54:60], 1.0)  # 占据率列 55-60
    bfactor = _num(line[60:66], 0.0)  # B 因子列 61-66
    return Atom(record, serial, name, resname, chain, resid, element, [x, y, z], occupancy, bfactor)  # 构造原子


def parse_pdb(source) -> PDBStructure:  # 解析 PDB
    """解析 PDB 文本或文件路径为结构对象（取第一个 MODEL）。

    参数:
        source: 文件路径或 PDB 格式字符串本身
    """  # 函数文档字符串
    if isinstance(source, (str, bytes)) and os.path.exists(str(source)):  # 路径分支
        try:  # 读取文件
            with open(str(source), "r", encoding="utf-8", errors="replace") as fh:  # 打开
                text = fh.read()  # 读全部
        except OSError as exc:  # 读取失败
            raise ValidationError(f"无法读取 PDB 文件: {source}") from exc  # 抛出校验异常
    elif isinstance(source, str):  # 直接给文本
        text = source  # 原样使用
    else:  # 其他类型非法
        raise ValidationError(f"source 必须为文件路径或 PDB 文本，实际为 {type(source).__name__}")  # 抛出类型异常
    atoms, in_model = [], False  # 原子表与 MODEL 内标志
    seen_first_model = False  # 是否处理过第一个 MODEL
    for line in text.splitlines():  # 逐行
        if line.startswith("MODEL"):  # 多模型文件进入第一个模型
            if seen_first_model:  # 已取完第一个模型
                break  # 提前结束
            in_model, seen_first_model = True, True  # 置标志
            continue  # 继续
        if line.startswith("ENDMDL"):  # 第一个模型结束
            break  # 结束解析
        atom = _parse_atom_line(line)  # 解析原子行
        if atom is not None:  # 原子记录
            atoms.append(atom)  # 收集
    if not atoms:  # 无原子记录
        raise ValidationError("PDB 数据中没有解析到 ATOM/HETATM 原子记录")  # 抛出校验异常
    return PDBStructure(atoms)  # 构造结构


class Trajectory:  # 分子动力学轨迹类（不可变）
    """多帧轨迹：帧坐标列表 + 轨迹级 RMSD 与回旋半径分析。"""  # 类文档字符串

    __slots__ = ("frames",)  # 限定字段集合

    def __init__(self, frames):  # 构造轨迹
        arrs = [np.asarray(f, dtype=np.float64) for f in frames]  # 帧坐标数组化
        if len(arrs) == 0:  # 至少一帧
            raise ValidationError("frames 不能为空")  # 抛出内容异常
        shape = arrs[0].shape  # 参考形状
        for i, a in enumerate(arrs):  # 逐帧校验
            if a.ndim != 2 or a.shape[1] != 3:  # 必须为 n×3
                raise ValidationError(f"第 {i} 帧坐标必须为 n×3 数组，实际形状 {a.shape}")  # 抛出形状异常
            if a.shape != shape:  # 各帧原子数一致
                raise ValidationError(f"第 {i} 帧原子数与第 0 帧不一致：{a.shape[0]} vs {shape[0]}")  # 抛出一致性异常
            if not np.all(np.isfinite(a)):  # 坐标有限
                raise ValidationError(f"第 {i} 帧坐标包含 NaN 或无穷大")  # 抛出有限性异常
        object.__setattr__(self, "frames", tuple(arrs))  # 固化帧元组

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("Trajectory 为不可变对象")  # 抛出属性异常

    def __len__(self) -> int:  # 帧数
        """返回轨迹帧数。"""  # 方法文档字符串
        return len(self.frames)  # 帧元组长度

    def __repr__(self) -> str:  # 开发者友好表示
        n = self.frames[0].shape[0]  # 每帧原子数
        return f"Trajectory({len(self.frames)} frames × {n} atoms)"  # 摘要输出

    def rmsd_series(self, reference="first", selection=None) -> np.ndarray:  # RMSD 序列
        """返回每帧相对参考构象叠合后的 RMSD 序列（Å）。

        参数:
            reference: ``"first"``（首帧）或 ``"average"``（帧平均构象）
            selection: 可选原子索引列表，仅对子集计算
        """  # 方法文档字符串
        frames = self._select(selection)  # 取子集帧
        ref = self._reference(frames, reference)  # 参考构象
        return np.array([rmsd(f, ref) for f in frames])  # 逐帧叠合 RMSD

    def radius_of_gyration_series(self, selection=None) -> np.ndarray:  # 回旋半径序列
        """返回每帧的回旋半径 Rg 序列（Å）。"""  # 方法文档字符串
        frames = self._select(selection)  # 取子集帧
        return np.array([radius_of_gyration(f) for f in frames])  # 逐帧计算

    def _select(self, selection) -> list:  # 帧子集
        """按原子索引列表取帧子集，None 表示全部原子。"""  # 方法文档字符串
        if selection is None:  # 全原子
            return list(self.frames)  # 原样
        idx = as_array(selection, "selection", ndim=1).astype(int)  # 索引数组
        if idx.size == 0 or idx.min() < 0 or idx.max() >= self.frames[0].shape[0]:  # 范围校验
            raise ValidationError("selection 索引越界或为空")  # 抛出范围异常
        return [f[idx, :] for f in self.frames]  # 切片帧

    @staticmethod
    def _reference(frames: list, reference) -> np.ndarray:  # 参考构象
        """解析参考构象选项并返回对应坐标矩阵。"""  # 静态方法文档
        if reference == "first":  # 首帧参考
            return frames[0]  # 首帧
        if reference == "average":  # 平均构象参考
            return np.mean(np.stack(frames), axis=0)  # 逐元素平均
        raise ValidationError(f"reference 只支持 'first' 与 'average'，实际为 {reference!r}")  # 抛出校验异常


def parse_trajectory(source) -> Trajectory:  # 解析多模型轨迹
    """解析多 MODEL 的 PDB 文本/文件为轨迹对象。

    参数:
        source: 文件路径或 PDB 格式字符串
    """  # 函数文档字符串
    if isinstance(source, (str, bytes)) and os.path.exists(str(source)):  # 路径分支
        try:  # 读取文件
            with open(str(source), "r", encoding="utf-8", errors="replace") as fh:  # 打开
                text = fh.read()  # 读全部
        except OSError as exc:  # 读取失败
            raise ValidationError(f"无法读取轨迹文件: {source}") from exc  # 抛出校验异常
    elif isinstance(source, str):  # 直接文本
        text = source  # 原样
    else:  # 类型非法
        raise ValidationError(f"source 必须为文件路径或 PDB 文本，实际为 {type(source).__name__}")  # 抛出类型异常
    frames, cur = [], None  # 帧列表与当前帧
    for line in text.splitlines():  # 逐行
        if line.startswith("MODEL"):  # 新模型开始
            cur = []  # 开新帧
            continue  # 继续
        if line.startswith("ENDMDL"):  # 模型结束
            if cur:  # 帧非空
                frames.append(np.array([a.coords for a in cur]))  # 固化帧
            cur = None  # 关闭当前帧
            continue  # 继续
        if cur is not None:  # 处于模型内
            atom = _parse_atom_line(line)  # 解析原子行
            if atom is not None:  # 原子记录
                cur.append(atom)  # 收集
    if not frames:  # 单模型文件回退为单帧轨迹
        single = parse_pdb(text)  # 按单结构解析
        frames = [single.coords]  # 单帧
    return Trajectory(frames)  # 构造轨迹


def superpose_rmsd(P, Q) -> tuple:  # 叠合 RMSD
    """把坐标集 P 刚性叠合到 Q 上，返回 (rmsd, 旋转矩阵, 平移向量)。

    内部复用 ``structure.geometry.kabsch_align`` 的 Kabsch 算法，
    两个坐标集原子数必须一致且都已去除平移自由度（质心对齐自动完成）。
    """  # 函数文档字符串
    P = as_array(P, "P")  # 校验 P
    Q = as_array(Q, "Q")  # 校验 Q
    if P.ndim != 2 or P.shape[1] != 3 or Q.shape != P.shape:  # 形状一致性
        raise ValidationError(f"P 与 Q 必须为同形状 n×3 数组，实际 {P.shape} vs {Q.shape}")  # 抛出形状异常
    if P.shape[0] < 3:  # 至少三点才能定义刚体变换
        raise ValidationError("至少需要 3 个原子才能进行刚体叠合")  # 抛出形状异常
    rotation, translation, r = kabsch_align(P, Q)  # Kabsch 求最优刚体变换与 RMSD
    p_mean = P.mean(axis=0)  # 源坐标质心
    full_translation = Q.mean(axis=0) - p_mean @ rotation.T  # 补全平移：t = q̄ − p̄Rᵀ，使 P@Rᵀ + t ≈ Q
    return float(r), rotation, full_translation  # 返回三元组


def rmsd_series(trajectory, reference="first", selection=None) -> np.ndarray:  # 便捷 RMSD 序列
    """从轨迹对象计算 RMSD 序列（Trajectory.rmsd_series 的函数式入口）。"""  # 函数文档字符串
    if not isinstance(trajectory, Trajectory):  # 类型校验
        raise ValidationError(f"trajectory 必须为 Trajectory 对象，实际为 {type(trajectory).__name__}")  # 抛出类型异常
    return trajectory.rmsd_series(reference=reference, selection=selection)  # 委托方法


def radius_of_gyration_series(trajectory, selection=None) -> np.ndarray:  # 便捷回旋半径序列
    """从轨迹对象计算回旋半径序列（Trajectory.radius_of_gyration_series 的函数式入口）。"""  # 函数文档字符串
    if not isinstance(trajectory, Trajectory):  # 类型校验
        raise ValidationError(f"trajectory 必须为 Trajectory 对象，实际为 {type(trajectory).__name__}")  # 抛出类型异常
    return trajectory.radius_of_gyration_series(selection=selection)  # 委托方法
