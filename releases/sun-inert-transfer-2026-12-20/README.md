# Inert primes and two truncations of a Clausen square

**Research notebook for review · 20 December 2026 · Anonymous**

These notes in Chinese extend the [companion draft](reference/sun_five.pdf), included byte for byte from `sun-five-congruences-2026-12-20`. They concern the central sum in Z.-H. Sun’s Conjecture 2.4. The original conjecture only asks for a first-level evaluation. All higher-level statements here are separate questions. The proof notes use Gross–Koblitz, finite character sums and elementary coefficient estimates. They do not use BSD. No priority, formal verification or independent refereeing is claimed. AI assistants participated in the derivation, exposition, numerical work and internal checking.

For primes $p\equiv5,7\bmod8$ and **every** positive integer $m$, write
$$
 \ell_s(m)=\sum_{n<mp^s}\binom{2n}n G_n/128^n,\qquad
 b_s(m)=\sum_{n<mp^s}\frac{(4n)!}{256^n n!^4},\qquad
 E_s(z)=z_s-p^2z_{s-2}.
$$
The common sequence $G_n$ is defined by (1) in the companion draft. For $s\ge2$ the notes give arguments for
$$
 v_p(E_s(\ell))\ge 2s+1,\qquad v_p(E_s(b))\ge 3s-1 .
$$

**Open question.** Does the stronger $3s-1$ estimate hold for $\ell$ at every level? Section 7 of the main note reduces it to the vanishing of one explicitly defined scalar per prime. The finite computations for eight primes in Section 8 give zero modulo $p^{30}$ for the normalized scalar. A second strengthening fails. At $p=7,m=1,s=3$, the expression $E_3(\ell)-7^3 E_2(\ell)$ has valuation eight. The analogous expression for $b$ has valuation at least nine.

## 阅读顺序

| 文档 | 问题及依赖 |
| --- | --- |
| [三角截断主笔记](triangle.md) | 第 1–5 节证明原始加权和的两步同余。第 6 节给出四项递推的反例。第 7–8 节给出加强界的判据和有限验证。 |
| [单重和的迹](greene-extension.md) | 处理奇秩符号、四次角色的非分裂循环和特征行列式。主笔记第 4 节用到这里的两层特值。 |
| [任意乘子下的列余子式](vector-five.md) | 在上一份笔记的迹公式上逐次去掉特征因子，给出单重和的加强递推。 |
| [二阶算子的平方转移](square-transfer.md) | 证明 $S^2 1=-p+Df$ 以及 $f$ 的逐次系数界，供主笔记第 2 节使用。 |
| [边界与一阶泛函](triangle-boundary.md) | 式 (8)–(11) 证明一阶泛函的缩放律，供主笔记第 7 节使用。早期的 $2s$ 界已由主笔记提高到 $2s+1$。 |

各笔记单独定义记号。尤其 $B(x)$ 为二次多项式，$b_s(m)$ 为单重和，$B_s$ 在两份单重和笔记的下标分别表示层数和项数。完整证明链要同时阅读主笔记及其引用的计算。第 7 节的充要条件没有消去标量本身。不得把第 8 节的有限结果外推到所有素数或所有层。

## 复算

用 Python 3.10 或更高版本在本目录运行，下列五个脚本只依赖标准库。每个脚本的标准输出保存在同名的 `.txt` 文件。可加 `-O` 复算。`multipliers.py` 统计若干候选界，部分失败记录是反例。

```sh
python -B checks/greene_checks.py
python -B checks/vector_five.py
python -B checks/multipliers.py
python -B checks/shifted_center.py
python -B checks/obstruction.py
```

[迹](checks/greene_checks.txt) · [余子式](checks/vector_five.txt) · [任意乘子](checks/multipliers.txt) · [移位与反例](checks/shifted_center.txt) · [一阶标量](checks/obstruction.txt)

[合稿](reference/sun_five.pdf)已经单独封存。本研究记录另有自己的[签名清单](RELEASE-MANIFEST.sha256)与[外部时间戳](timestamp/VERIFICATION.md)。安装 `cryptography` 后运行 `python -B verify_release.py` 核对清单及签名。作者声明的[开启流程](AUTHORSHIP-PROTOCOL.md)和[权利说明](RIGHTS.md)随包附上。公开托管账户及已有论文的引用可能产生身份关联。
