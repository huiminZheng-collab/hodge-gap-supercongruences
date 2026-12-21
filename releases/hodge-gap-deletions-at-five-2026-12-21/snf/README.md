# 初始筛法的独立审查与五进加强

沿用完整有理本原轨道、下参数全为 1、参数值 $+1$、好素数 5、实际稳定极化端点因子及几何比较的假设。令 $C$ 为除去分母 2、3、4 后的其余轨道，$a_5$ 为其中五进零剩余的个数。

* [独立审查](AUDIT.md)用幂极限和增广矩阵的子式，复现原稿的排除计数。原 Python 对数例程的实际保证是 216 位，足以覆盖使用的 207 位。原不等重数样本包含对角线。原先通过的 32 组只是按各前缀分别存在可解分支，其中 $(9,22)$ 在四步长前缀只通过一个分支。
* [奇数步长与全标签判据](ODD-STEPS.md)补足 $u\equiv3\bmod4$ 的步长。若 $r\ge2$，任意单轨道核 $kO_m$ 均有 $a_5\le16$，无需限定 $m\le30$。原筛的 949 个双轨道样本全部排除。
* [混合模与数字降位联立](bridge.md)进一步排除 $a_5=16$ 的最后 8 个单轨道核，将单轨道上界降至 15。
* [正整数和搜索](POSITIVE-SUMS.md)将任意混核的上界由 208 压至 35。结论用本包的[初等估计](range.md)给出初始上界和分母范围，未证明 35 可以达到。空核 $C=\varnothing$ 时这些必要条件不能单独解决三个自由重数。

使用 Python 3.10 及以上版本的标准库，在本目录运行以下四个命令。

```text
python -B audit.py
python -B bounds.py
python -B exact.py
python -B bridge.py
```

对应的原始记录为 [audit.txt](audit.txt)、[bounds.txt](bounds.txt)、[exact.txt](exact.txt)与[bridge.txt](bridge.txt)。后三个驱动使用 [cuts.py](cuts.py) 和 [mix.py](mix.py) 中的辅助函数。请保留断言。这里只做了本地计算和数学复核。
