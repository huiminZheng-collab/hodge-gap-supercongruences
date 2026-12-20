# Hypergeometric truncations and the Hodge gap

**Anonymous research notes for review · 20 December 2026 · Chinese text**

For ordinary hypergeometric truncations we give a test for any requested slope using finitely many congruences and one exact resultant. Failure can first occur at an arbitrarily late layer when the rank varies. A separate argument at the smooth point $-1$ gives the predicted precision for an actual filtered Frobenius factor with the specified gap. A reciprocal-pair test screens rational motives of small rank. A companion calculation proves the vanishing of a triangular boundary term by reflection. These claims have had internal checks only. The full Roberts–Rodriguez Villegas conjecture remains open in these notes.

## 阅读顺序

先区分三个问题。给定一个目标指数 $r$，截断是否达到它？几何上含极端霍奇线的因子是否真的有这个间隙？怎样从那个因子的滤过推出同余？以下各稿中的局部符号独立，如数位算子的有限商矩阵与行列式级数均可能用 $B$ 表示。

1. **从解析数据判断全层。** [单标量结式](scalar.md)和[首败层定理](spectral/FIRST-FAILURE.md)对奇素数、下参数全为 1、上参数经撇号后重排、符号 $\pm1$、首层为单位的情形成立。对目标 $r$，最多检查 $2r-2$ 个低阶系数，再检验一个 $p$ 进标量是否精确为零。一般须先在原环求余，再去全分歧域取范数。$r=2$ 时非平凡分支的范数赋值就是首败层。一般 $r$ 还给出首败层公式与上下界。该判据以解析单位根为准。
2. **反例与几何审查。** 在 $p=5$ 的上参数 $(1/3,2/3,(1/2)^k)$ 中，两种符号各自都能让精度 $2s$ 在任意指定的 $S\ge2$ 才首次失败，其后精度恰为 $s+S-1$。这里 $(1/2)^k$ 表示重复 $k$ 次，秩允许改变。此结果排除跨秩统一的固定层数外推，未给出原猜想反例。[低维排除证书](counter/README.md)在文中明列的有理纯部、极化与迹假设下，对 $3\le d\le10$ 的 1156 个参数与符号组合中 1131 个证明 $r=1$。[两个六阶例子](counter/TWO-EXCLUSIONS.md)可用更短的有限域论证复核。
3. **从滤过推出同余。** [光滑纤维证明稿](smooth.md)第 1–5 节给出 $\tau=-1$、奇素数、完整分母轨道、普通情形下的结果。对于文中指定的 Asakura 实现，只要含两端的实际滤过 Frobenius 直和因子有间隙 $r$，就有 $F(Np^s)-\gamma_p F(Np^{s-1})\in p^{rs}\mathbf Z_p$，对所有正整数 $N,s$ 成立。无需已知投影整性。第 7–8 节列出其他实现的整族比较条件。仅知道一个局部多项式有因子并不足够。[全乘子附录](spectral/SMOOTH-FINITE.md)则在已知精确循环极小多项式的前提下给出有限判据，不调用几何比较。
4. **三角截断的独立结果。** [反射稿](clausen/reflection.md)与[两状态稿](spectral/CLAUSEN-TWO.md)针对 Clausen 平方的三角截断。可按前稿 §§2–7、后稿 §§1–4 的顺序阅读，后稿重新证明所需的初始精度。反射提升 $z^p/(z^p+(1-z)^p)$ 使中心边界标量精确消失。取 $u=1/4$、$p\equiv5,7\bmod8$ 时 $L_s-p^2 L_{s-2}\in p^{3s-1}\mathbf Z_p$，对 $s\ge2$ 及任意正乘子成立。一般互补有理参数、$p\ge5$ 时引入第二个带权和，每个数位的一步误差均在 $p^{3s}$ 内。直接外推至 3 已有反例。[内部检查记录](clausen/audit.md)说明与本仓库早先版本 sun-inert-transfer-2026-12-20 及 sun-five-congruences-2026-12-20 的关系。三角截断的边界与 RRV 标准截断的分母余式是不同的对象。

### 把判据接到奇异点

[低权线与几何分母](geometric.md)在 $+1$ 处给出了更具体的进展。对互补偶数阶 $d=2e\ge4$，两个行列式自动带有同一显式线性因子。结合标准全迹规范，恰可抵消惯性不变量中的低权线。在其余纯部只需检验指定低斜率根处的消失重数及有限条整性条件。低权线的符号在 397 组数据上相符。对 $p=5$ 的一个真实六参数例，这个共同因子使未经变形的结式严格为零，但目标 $r=3$ 在第一层就失败。该例的几何间隙为 1。

## 复算

用 Python 3.10 或更高版本，在本目录执行。首行只需标准库，第二行另需 NumPy 及 PARI/GP 可执行文件。若可执行文件不在搜索路径中，请在 --gp 后填写它的绝对路径。完整重算的伽马路线可能需要数分钟。第三行使用 Python cryptography 检查签名和两个清单。脚本使用断言，计算时请勿启用优化模式。

~~~sh
python -B replay.py
python -B replay.py --full --gp gp --jobs 4
python -B verify_release.py
~~~

replay.py 在各子目录分别运行程序，比较输出的每一行，忽略首尾空行、行末空白与换行风格。其余说明如下。

* smooth 中用 PARI/GP 2.15.5 生成局部因子，Python 路线从截断系数恢复矩阵。共 87 例，包括 45 例非分裂数据。
* counter 中完整重算用 Morita 伽马和独立的有限域 Gauss 和两条路线复核 4939 个迹。更换软件版本后如有差异，应先检查系数顺序、符号以及低权项。
* spectral 中分别检验延迟族、Weierstrass 除法、变形结式以及不依赖数位乘子的两状态交叉积。clausen 中另用数位乘子直接验证 834 次两状态同余。check_original.py 用孙氏卷积直接比较 4182 个系数和 93 条同余。
* 两个清单覆盖研究材料及其来源承诺。[匿名声明协议](AUTHORSHIP-PROTOCOL.md)与[外部时间戳](timestamp/VERIFICATION.md)说明如何分别验证。时间戳证明特定摘要的时间，不能认证证明正确性、作者身份或优先权。

## 开放边界

光滑稿未处理奇异纤维 $+1$ 的一般滤过比较，也未覆盖 $p=2$。筛查余下的 25 个数据不由排除法确定其全部几何分解。给定精度下的零不能代替精确的标量等式。原问题参见 [Roberts–Rodriguez Villegas，猜想 1](https://arxiv.org/pdf/1803.10834v1#page=3)。本次为使用 AI 辅助推导与交叉检查的研究记录，尚待外部独立审阅，未作形式化验证或首创性主张。
