# 有限检查怎么复跑

[首页](../README.md) · [基础讲义](../docs/lecture.md) · [进展与依赖](../PROGRESS.md) · [实际输出](results)

从仓库根目录运行。Python 3.10 或以上，开启断言。检查脚本没有联网步骤。前两条只依赖标准库，第三条另需 NumPy。本次计算环境为 Python 3.11.9、NumPy 2.4.3。

```sh
python -B verify.py
python -B verify.py --sieve
python -B verify.py --windows
```

可以同时传 `--sieve --windows`。后两项可能耗时较长。[统一入口](../verify.py)逐项比对存档数值。看到 `PASS` 表示所选的有限计算符合预期，不能代替证明中关于置换群、分解、投影或条件分布的引理。

## 1　默认检查

| 程序 | 检查内容 | 结果 |
| --- | --- | --- |
| [examples.py](examples.py) | 八个多项式逐点取像，素数上限 2,000 | [303 个素数](results/examples.txt)。误差均不超过 5/4，限这个样本 |
| [fibers.py](fibers.py) | 研究讲义第 3.2 节，枚举 $`3\le n<60`$ 且部件至少为 2 的分拆 | [831,818 个分拆和九行初筛结果](results/fibers.txt) |
| [degree12.py](degree12.py) | 研究讲义第 3.3 节，在块大小 2、3、4 时分别枚举仿射群与块稳定子之间的群 | [12、14、11 个群](results/degree12.txt) |
| [margins.py](margins.py) | 以分数重算 V4-084 的两个末端利差和 V0-065 的最后标量不等式 | [最紧处保持正余量](results/margins.txt) |
| [residual.py](residual.py) | 直接容斥计算 22,800 次两个剩余模板的共同密度 | [两个模板都违反末纯五次界](results/residual.txt) |

**十二次为什么能穷举。** 设 $`A`$ 是模 12 仿射群。用形如 $`xA`$ 的左陪集为状态，按左乘 $`A`$ 的轨道合并成双陪集。每个包含 $`A`$ 的子群都是若干双陪集之并。给定目标群，只要当前群是真子群，就能从目标群中选一个尚未出现的双陪集代表加入，取闭包后仍在目标内。故逐步扩张可达所有中间群。是否有不动点按每个实际置换统计，不把它当成陪集常数。

这里的 [fibers.py](fibers.py) 和 [degree12.py](degree12.py) 是重写的实现。讲义所用的[原版程序](original/check.py)也保留，便于对照[历史记录](original-log.txt)和[本次复跑](results/original.txt)。12、28 次在中间表出现的原因和后续排除见讲义，不能把每一行看成一个例子。

## 2　为什么 24,000 次筛选会打印 UNRESOLVED

直接调用原始筛选器的命令如下。

```sh
python -B checks/original/V5-005-check.py 24000
```

[本次完整输出](results/sieve-24000.txt)复现了原稿的两行记录。原讲义的[旧版程序](original/check.py)也已[复跑](results/original.txt)，九条初筛记录与三个中间群计数均与原记录一致。

按 [V5-005](../manuscripts/V5-aux.txt#L161-L220) 的输入，计算先使用结构引理限制分解模板，再检查可行的极小重数。[V5-006](../manuscripts/V5-aux.txt#L223-L263) 第五节给出的预期结果是 603 个模板，2,724 个排列，只余两个模板。二者都在 $`n=22800`$，且共享

```math
 E=\{6,9,10,15,25,57,128\},\qquad
 \beta(E)=\sum_{\varnothing\ne S\subseteq E}
 \frac{(-1)^{|S|+1}}{\operatorname{lcm}(S)}
 =\frac{2533}{7600}.
```

由特殊纤维等式 $`t=12(\beta+1/n)=4`$。两行的末端都是纯五次，而 V5-006 第四节给出

```math
 t\le24\left(\frac15-\frac1{25}+\frac1{250}\right)=\frac{492}{125}<4.
```

所以这两个模板都不能给出原题的解。`--sieve` 检查残留名单和两行的共同参数。默认的 `residual.py` 只对已给定的重数集合核算最后几行，单独运行它不能证明上述名单穷尽。

原始文件的 SHA-256 按上游记录核对。下载后若发生了换行转换，摘要可能改变。

| 文件 | SHA-256 |
| --- | --- |
| [check.py](original/check.py) | `ebe14921f1b9ec17ff53054278e2b5323e7dae98fc1175df56a052f293b4711d` |
| [V5-005-check.py](original/V5-005-check.py) | `09ab589fbf5f267a81ba7fe8e6722ebb9da8ac3156844b466aa8ab1278185a1a` |

## 3　两项 NumPy 计算

按 [V2-054](../manuscripts/V2-ratios.txt#L1157-L1305) 第五节和 [V2-057](../manuscripts/V2-ratios.txt#L1443-L1578) 的附核说明，从 V2-041C 取所需的公共定义，分别拼成两个独立可执行的文件。两者的定点比例单位均为 $`10^{-9}`$。没有把 V2-041C 的其他计算结果算作这两项的验证。

**[V2-054.py](V2-054.py)** 的[实跑输出](results/V2-054.txt)中，HP、P、H 三类分别为 352、68、76 个窗口。另有六个短分支，按正文第四节，PP5、U5、U5h 取第四列，J5、J5h 取第一列，J5r 取第二列。其余列为不同前提下的诊断值。对适用的列有

```math
 6\cdot166275249=997651494<10^9 .
```

**[V2-057.py](V2-057.py)** 的[实跑输出](results/V2-057.txt)为三个各含 1,866 个词的表。最大值为 124505783，满足 $`8\cdot124505783<10^9`$。该计算用于 $`\alpha=1/8`$ 时排除纯五次层，不能单独排除这个比例。

## 4　未由程序核定的内容

上述程序没有证明所有真实分解都满足模板假设，也没有重证 FPP 系列的旧引理。专题 18 的九步证书、专题 66 之后的外部分析输入及任意程序的共同估计均未纳入这个运行器。
