# 概率论的编写与编译

本册按事件和计数、连续分布与矩、统计极限、几何取样、微观物理、随机过程与参数估计编排。

- 董兴习 [《高中物理竞赛二轮讲义》固定版本](https://github.com/xingxidong/physics-competition-second-round/tree/dac8415baf6ea0286990757439086f252c8ff3b4/sample/xes-second-round) 中，第 13 章提供条件概率、能量变换、信息熵及统计平衡的部分例习题和插图。H2 与 H6 的选节用于系综、占据数与量子读数。这些选材在本册重新分讲、编号、组合题目与集中解答，并调整为统一开本。
- 董兴习 [《物理竞赛二轮讲义》固定版本](https://github.com/xingxidong/physics-olympiad-round2-lectures/tree/482b6acf3eea5d3878234b25ab0a12da7b2c7b2a/output/book) 中，“运动和静力进阶”第一讲提供角分布、入射截面和探测面的案例，“热学进阶”第一讲提供分子速度与碰撞抽样，“近代物理进阶”的选节提供两体衰变的能谱与光子统计，“数学方法_随机抽样”提供蒙特卡罗误差的三个算例。
- original/ 为本册编写的计数与条件推断、基本离散族、连续密度与次序统计、中心极限定理与实验设计、信息读出、时间取样、占据数、量子概率、复合计数、马尔可夫链及小样本区间推断。special/ 为本册增写的探测器选择事件、随机弦与空间泊松过程、扩散首达、有限记录的参数估计和加权拟合。
- main.tex 为编译入口。在装有 ctex、Fandol、TikZ、pgfplots 与 AMS 数学宏包的 TeX Live 环境中，从该目录连续执行两次 `xelatex main.tex`，即可更新全部题号、图号与目录。图形代码随题保存在对应 .tex 文件或 figures/ 内。

“从速度样本到碰撞样本”对照一轮《热学》第二讲《理想气体的内能》的“整体流动与无规则运动的分离”。本册从该节的速度分解进一步推到任意朝向截面的动量通量，增写两股漂移气体混合练习及两图。扩散例另改为有有限激发寿命的两端收集，以收集率的长寿命展开连接到平均首达时间。[固定版本讲稿](https://github.com/xingxidong/physics-olympiad-lectures/tree/64c83c47c778eebd92cb795d02d58bce0cb3f377/output/热学/latex/02_理想气体的内能)
