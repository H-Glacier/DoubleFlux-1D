# 文件计算流程整理

本项目使用 MATLAB 求解一维欧拉方程（Euler Equations），采用真实气体状态方程（Cubic EOS for Nitrogen）和双通量（Double-Flux, DF）模型。时间推进使用三阶 Runge-Kutta (RK3) 方法，空间离散使用 HLLC 格式。

## 1. 总体流程 (`main.m`)

主程序 `main.m` 控制整个模拟的初始化、时间推进和结果输出。

### 1.1 初始化
1.  **设置参数**: 网格数量 `Nx`，CFL 数，物理区域 `[a, b]`。
2.  **初始条件**: 设定初始温度 `T0`，速度 `u0`，压力 `p0`。
3.  **计算初始密度**: 调用 `getRhofromTandP(T0, p0)`，通过求解三次状态方程得到密度 `rho0`。
4.  **构建变量**:
    *   原始变量 `V = [rho; u; p]`
    *   守恒变量 `W = [rho; rho*u; E]` (通过 `primitivesToConservatives` 计算)

### 1.2 时间推进循环
循环直到达到 `t_final`。

1.  **计算时间步长 (`dt`)**:
    *   调用 `getSos(V)` 计算声速。
    *   根据 CFL 条件限制 `dt`。
2.  **RK3 时间积分 (Double-Flux Model)**:
    *   在每个 RK 子步中，**冻结**热力学参数 $\gamma^*$ (`gammaS`) 和 $e_0^*$ (`e0S`)。
    *   **第一步**:
        *   计算 `gammaS, e0S = getGammaSandE0S(V)`。
        *   计算右端项 `RHS = getRHS_DF(W, V, gammaS, e0S)`。
        *   更新守恒变量 `k1`。
        *   更新原始变量 `Vk1 = updatePrimitives_DF(k1, gammaS, e0S)`。
    *   **第二步**:
        *   利用 `Vk1` 再次计算 RHS。
        *   更新 `k2` 和 `Vk2`。
    *   **第三步**:
        *   利用 `Vk2` 计算 RHS。
        *   更新最终的 `W`。
        *   更新最终的原始变量 `V = updatePrimitives_DF(W, gammaS, e0S)`。
3.  **输出与检查**:
    *   每隔一定步数调用 `printInfo`。

## 2. 核心计算模块

### 2.1 数值通量与源项
*   **`getRHS_DF(W, V, gammaS, e0S)`**:
    *   负责计算 $\partial W / \partial t$ 的右端项。
    *   进行一阶重构（Periodic Boundary）。
    *   调用 **`HLLC_DF`** 计算界面通量。
    *   计算通量差分 `-(flux_R - flux_L) / dx`。
*   **`HLLC_DF(V_L, V_R, gammaS, e0S)`**:
    *   实现 HLLC 近似 Riemann 解算器。
    *   使用冻结的 `gammaS` 和 `e0S` 来封闭方程组，使得通量计算类似于理想气体。
*   **`updatePrimitives_DF(W, gammaS, e0S)`**:
    *   根据 Double-Flux 模型的代数关系，从守恒变量 `W` 反解出原始变量 `V`。
    *   公式：$p = (\gamma^* - 1)(E - \rho e_0^* - 0.5 \rho u^2)$。

### 2.2 热力学与状态方程 (EOS)
这些函数处理真实气体性质（N2），基于 Cubic EOS 和 NASA 多项式。

*   **`getThermo(T)`**:
    *   **基础函数**。计算 EOS 参数 $a, b, R$ 及其对温度的导数。
*   **`getGammaSandE0S(V)`**:
    *   **DF 模型核心**。计算等效比热比 $\gamma^*$ 和参考内能 $e_0^*$。
    *   依赖链：`getTfromPandRho` -> `getEnergyfromTandRho` -> `getSos`。
*   **属性计算**:
    *   **`getRhofromTandP(T, p)`**:求解三次方程计算密度。
    *   **`getPfromTandRho(T, rho)`**: 显式计算压力。
    *   **`getTfromPandRho(p, rho)`**: 已知压力和密度反求温度。使用 **Newton-Raphson 迭代**，因为 $p(T, \rho)$ 对 $T$ 是非线性的。
    *   **`getEnergyfromTandRho(T, rho)`**: 计算比内能（包含理想气体部分和真实气体修正）。
    *   **`getSos(V)`**: 计算声速。涉及复杂的热力学导数计算。

## 3. 文件依赖关系图

```mermaid
graph TD
    Main[main.m] --> Init[Initialization]
    Main --> Loop[Time Loop]

    Init --> GetRho[getRhofromTandP]
    
    Loop --> GetSos[getSos]
    Loop --> RK3[RK3 Integration]

    RK3 --> GetGE[getGammaSandE0S]
    RK3 --> GetRHS[getRHS_DF]
    RK3 --> UpPrim[updatePrimitives_DF]

    GetRHS --> HLLC[HLLC_DF]

    GetGE --> GetT[getTfromPandRho]
    GetGE --> GetE[getEnergyfromTandRho]
    GetGE --> GetSos

    GetRho --> GetThermo[getThermo]
    GetSos --> GetT
    GetSos --> GetThermo
    
    GetT --> GetP[getPfromTandRho]
    GetP --> GetThermo
    GetE --> GetThermo
```
