# Jacobi ⇒ Bianchi：把 N 条独立恒等式压成 1 条结构输入 + N−1 条零步推论

`JacobiBianchi.lean` 用 Lean 4 核心（无 Mathlib）实现这条归约链：**Bianchi 第一恒等式不是新定理，而是对易子 Jacobi 恒等式的另一种书写。**

## 1. 载体与结构输入

载体取 2×2 上三角整数矩阵（写成整数对 `Int × Int`），乘法为

```
(a, b) * (c, d) = (a c, a d + b c)
```

这是具体的非交换结合环，因此不需要把结合律、分配律当公理：它们被**证明**（`umul_assoc`、`umul_add`、`uadd_mul` 等 9 条环引理）。在它之上定义对易子

```
[x, y] = x y − y x
```

与曲率算子

```
R(x, y, z) = [[x, y], z]
```

于是唯一的结构输入是 Jacobi 恒等式，而它本身也是定理（`jacobi`），不是公理。

## 2. 量化表：旧 N 条独立 → 新 1 条 + N−1 条零步

| 恒等式（旧体系各自独立证明） | 新体系中的地位 | 证明代价 |
|---|---|---|
| Jacobi 恒等式 `[x,[y,z]] + [y,[z,x]] + [z,[x,y]] = 0` | 唯一结构输入 `jacobi` | 1 条定理 |
| Bianchi 第一（标准循环书写 `R(x,y,z)+R(y,z,x)+R(z,x,y)=0`） | `bianchi_first` | `exact jacobi`，0 行 |
| Bianchi 第一（轮换书写，加法项换序） | `bianchi_first_rot` | 2 次 `rw`，0 新论证 |
| Bianchi 第一（逆序书写，括号嵌套反向） | `bianchi_first_rev` | 2 次 `rw`，0 新论证 |
| 曲率算子反对称 `R(x,y,·) = −R(y,x,·)` | `curv_antisym` | 由 `ucomm_antisym` 与符号引理，0 新论证 |
| 三种书写同时成立（打包） | `bianchi_all_orders` | 三元组装配，0 行 |

计数在 Lean 里被显式固定：

```
old_independent_theorems = 6
new_structural_inputs    = 1
new_zero_step_corollaries = 5
bookkeeping : 6 = 1 + 5   -- 由 rfl 判定
```

即旧体系 6 条要各自组织证明；新体系 1 条结构输入（Jacobi）之后，其余 5 条全是对它的实例化或纯加法重排。

## 3. 定理清单（20 条）

环引理：`uadd_assoc`、`uadd_comm`、`uadd_zero`、`uadd_neg`、`umul_assoc`、`umul_add`、`uadd_mul`、`uneg_mul`、`umul_neg`。

对易子：`ucomm_antisym`、`ucomm_neg_left`。

主定理：`jacobi`。

推论：`bianchi_first`、`bianchi_first_rot`、`bianchi_first_rev`、`curv_antisym`、`bianchi_all_orders`。

簿记：`bookkeeping`、`corollary_inventory`。

## 4. 公理依赖（`#print axioms` 实测）

| 定理 | 依赖 |
|---|---|
| 全部环引理、`ucomm_antisym`、`ucomm_neg_left`、`curv_antisym` | `propext` |
| `jacobi` 及全部 Bianchi 推论 | `propext`, `Quot.sound` |
| `bookkeeping` | 无 |

没有 `Classical.choice`，没有 `sorryAx`，没有 `axiom` 声明。换言之：**公理数量为零（相对于 Lean 逻辑本身），Jacobi 由环公理证明，Bianchi 由 Jacobi 实例化。**

## 5. 这一层证明了什么、没证明什么

**证明了**：在非交换结合环上，曲率的三重对易循环和恒为零，且这不是新事实，而是 Jacobi 恒等式的重排；因此任何几何设置里，只要 Jacobson 型对易子代数成立，Bianchi 第一就不需要重新证明。

**没证明**：完整张量形式的 Bianchi 第一恒等式 `R(X,Y)Z + R(Y,Z)X + R(Z,X)Y = 0`（含 `∇_{[X,Y]}` 项与无挠条件）。Lean 文件覆盖的是"曲率即三重对易"的组合骨架；把 `∇_{[X,Y]}` 吸收进 `∇` 的对易子需要额外的联络/挠率结构，属后续扩展。第二 Bianchi（协变导数循环和）同理，需要 `∇` 的导子结构。

**这也正是本归约的意义**：几何里被当作独立公理或独立定理的 Bianchi 型恒等式，其代数内容就是一条 Jacobi；多出来的部分（挠率、协变导数、张量性）是联络结构的工作，不是恒等式本身的工作。

## 6. 运行

```powershell
powershell -ExecutionPolicy Bypass -File verify.ps1
```

编译器：Lean 4.30.0（x86_64-w64-windows-gnu），`D:\Research\Tools\_lean_downloads\lean430\lean-4.30.0-windows\bin\lean.exe`。编译清洁通过，无 sorry，无 admit，无 warning。
