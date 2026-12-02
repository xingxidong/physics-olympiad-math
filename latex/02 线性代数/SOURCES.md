# 线性代数的编写与编译

本册根据同一作者公开课程中的数学讲解和物理案例重新组织，增写独立专题。

- [物理竞赛二轮讲义，所用版本](https://github.com/xingxidong/physics-olympiad-round2-lectures/tree/482b6acf3eea5d3878234b25ab0a12da7b2c7b2a)
- [物理竞赛一轮讲义，理论小节、建模顺序与图文样式来源](https://github.com/xingxidong/physics-olympiad-lectures/tree/64c83c47c778eebd92cb795d02d58bce0cb3f377)

- “线性代数与物理系统的结构”重编为方程组、本征方向、矩阵动力学三讲，题设配图已展开到正文。原文件为 output/book/大学物理中的数学方法.tex。
- 节点电网络一讲据 output/book/电路进阶/lecture2.tex 及其例题、集中练习和解答。
- 约束振动一讲据 output/latex/动力学综合_手写讲义修订版/lecture4.tex。
- 近轴传输与偏振分别选编 output/book/光学进阶/lecture1*.tex 和 lecture4*.tex 的有关段落。
- 按本册顺序撰写测力投影、斜率和零点估计、加权最小二乘、奇异值、网络关联矩阵与舒尔补，配有独立例题及集中练习；另撰写瑞利商和约束谱专题以及端口电阻的综合讲。

## 与一轮 61 讲理论合订本的教学对照

- 静力学第二讲《共点力与刚体平衡》的“方程独立性和退化构型”“未知反力为何有时不能唯一确定”以等距三支点刚梁说明两条平衡方程与三未知反力。第一讲“把一次平衡测量写成矩阵”保留其装置，给出反力的仿射解族、只能受压时的参数区间，并改用中央劲度为两倍的弹簧，从刚梁变形推到矩阵及其转置。第三讲末基础练习 A.18 将载荷缓慢横移，求得首个脱离载荷位置、分段读数及实际间隙。三支承原型与平衡关系取自一轮原讲，矩阵推导、移动载荷和本册四幅图为此次重写。[静力学第二讲理论原稿](https://github.com/xingxidong/physics-olympiad-lectures/blob/64c83c47c778eebd92cb795d02d58bce0cb3f377/output/%E9%9D%99%E5%8A%9B%E5%AD%A6/latex/02_%E5%85%B1%E7%82%B9%E5%8A%9B%E4%B8%8E%E5%88%9A%E4%BD%93%E5%B9%B3%E8%A1%A1/theory.tex)
- 振动与波第一讲《机械振动》的状态图采用归一化的位移与速度，利用两种读数确定相位。本册第三讲保留双振子拍振的完整正向推导，第六讲例“对称双振子与拍振包络”引用该节，将求解重心移到首次包络节点，用两个不同物块的位置与速度读数反推瞬时速率。文中明确给出此读数圆的采样时刻，与单一振子的连续相轨迹分别建立。[机械振动状态图原稿](https://github.com/xingxidong/physics-olympiad-lectures/blob/64c83c47c778eebd92cb795d02d58bce0cb3f377/output/%E6%8C%AF%E5%8A%A8%E4%B8%8E%E6%B3%A2/latex/01_%E6%9C%BA%E6%A2%B0%E6%8C%AF%E5%8A%A8/knowledge-oscillator-state.tex)

## 编译

在本目录用带有中文字体 Fandol、ctex 和 TikZ 的 TeX Live 环境运行以下命令。第一遍建立图号，后两遍收敛目录和交叉引用。全部图直接写在各讲 TeX 文件中。

```sh
xelatex -interaction=nonstopmode -halt-on-error main.tex
xelatex -interaction=nonstopmode -halt-on-error main.tex
xelatex -interaction=nonstopmode -halt-on-error main.tex
```
