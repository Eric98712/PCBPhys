# 独立截面参考与网络对照

[验证结果](si-validation.md) · [模型定义](si-physics.md) · [参考脚本](../benchmarks/si_coupled_reference.py) · [保存结果](../artifacts/si/reference/coupled.json)

这里单独构造两类零厚度参考解。它们和主程序使用相同的理想导体、无损、非磁性和准静态假设，采用不同的场表示。它们适合发现单位、模态归一化、边界、耦合符号和离散化问题。对有限铜厚另用完整二维三角形网格。

## 零厚度对称带状线

两根宽 $W$ 的线置于两无限大平面的中面，边缘间隙为 $G$，每侧平面到中面的距离为 $h$。令 $w=W/h$、$g=G/h$，$a=\pi g/4$，$b=a+\pi w/2$。变换 $u=\sinh^2(\pi z/(2h))$ 将右上象限内的半条带映到上半平面。中线偶模为磁壁，奇模为电壁，对应实轴上的接地终点为 $-1$ 和 0。令

$$
 k_e=\frac{\cosh a}{\cosh b},\qquad
 k_o=\frac{\sinh a}{\sinh b},\qquad
 K(m)=\int_0^{\pi/2}\frac{d\theta}{\sqrt{1-m\sin^2\theta}} .
$$

每线的模态阻抗与有效介电常数为

$$
 Z_m=\frac{K(k_m^2)}{2\epsilon_0 c\sqrt{\epsilon_r}\,K(1-k_m^2)},\qquad
 \epsilon_{\mathrm{eff},m}=\epsilon_r.
$$

这里椭圆积分使用参数 $k^2$。程序在对数域求 $k$，再用 `ellipkm1` 计算接近端点的比值。对均匀介质还会用下面的电荷积分法复核。

## 微带线及第二套带状线参考解

在右侧铜片上取无量纲位置 $x=(w+g)/2+(w/2)\cos\theta$，把电荷乘以坐标雅可比后按 $\cos(n\theta)$ 展开。这个选择允许边缘电荷呈距离负二分之一次方。镜像铜片贡献由偶模加、奇模减得到。直接作用的距离为 $|x-x'|$，镜像为 $x+x'$。

把核拆为 $-\log d+H(d)$，$d$ 是用 $h$ 归一化的距离。对微带线，界面点电荷在接地介质板上的镜像给出

$$
 H(d)=\frac{1+\rho}{2}\sum_{n=1}^\infty(-\rho)^{n-1}\log(d^2+4n^2),\qquad
 \rho=\frac{\epsilon_r-1}{\epsilon_r+1}.
$$

带状线使用 $H(d)=\log[d/\tanh(\pi d/4)]$，$d=0$ 的连续极限为 $\log(4/\pi)$。直接作用奇异项的 Galerkin 矩阵在当前归一化下为对角矩阵，元素依次是 $\log(4/w)$ 和 $1/(2n)$。剩余光滑部分用三倍展开阶数的 Chebyshev 节点积分。单位电位方程求出的常数项乘以 $\pi\epsilon_0(1+\epsilon_r)$ 得到微带线每模态电容，带状线的系数为 $2\pi\epsilon_0\epsilon_r$。

分别取介电常数 1 和目标介电常数，获得 $C_0,C$，再代入[截面公式](si-physics.md)。参考求解限制为 $w\le4$、$g/w\ge0.05$、$g\le5$、$\epsilon_r\le8$。微带基准用 24 阶，另存 40 阶复核。三种间距的对照只能说明这些试点的行为，不能外推到任意极窄间隙。

## 用反射级数核对四端口

长度固定为 50 mm，每线参考阻抗 50 Ω。设某模态 $\rho_m=(Z_m-R_0)/(Z_m+R_0)$、$p_m=\exp(-j2\pi f t_m)$。对均匀无损线，两端多次反射的闭式和为

$$
 r_m=\frac{\rho_m(1-p_m^2)}{1-(\rho_m p_m)^2},\qquad
 t'_m=\frac{p_m(1-\rho_m^2)}{1-(\rho_m p_m)^2}.
$$

端口 1 激励时，$S_{11}=(r_e+r_o)/2$，$S_{21}=(r_e-r_o)/2$，$S_{31}=(t'_e+t'_o)/2$，$S_{41}=(t'_e-t'_o)/2$。基准中 `s_max_abs` 是对不同截面参数应用同一闭式和后所得复数差的绝对值最大值，包含相位影响。测试集还将[物理导体坐标下的矩阵指数解](../tests/test_si_network.py)与实际多段级联逐项比较，覆盖有损与无损、端口反向及 RC 加载。

## 有限铜厚二维网格

[scikit-fem 对照](../benchmarks/si_rectangular.py)在完整垂直截面上划分 P1 三角形，矩形铜内节点固定为单位电位，外边界条件与主程序对齐。分别求真空和实际介质的势，累加导体节点的通量，再用介质区域能量计算参与度。这里取外域 $24h$，主程序用分辨率 16。三角形网格参数依次取 8、16、32。保存每个模态的原始值及 $x_\mathrm{SI}/x_\mathrm{P1}-1$，见[完整记录](../artifacts/si/reference/rectangular.json)。两者都截断了开放空间，共有的外域偏差不进入这个差值。
