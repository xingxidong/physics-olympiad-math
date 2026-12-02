# 矢量运算的编写与编译

本册根据同一作者公开课程中的数学讲解和物理案例重新组织，增写独立专题。

- [物理竞赛二轮讲义，所用版本](https://github.com/xingxidong/physics-olympiad-round2-lectures/tree/482b6acf3eea5d3878234b25ab0a12da7b2c7b2a)
- [物理竞赛一轮讲义，理论小节、建模顺序与图文样式来源](https://github.com/xingxidong/physics-olympiad-lectures/tree/64c83c47c778eebd92cb795d02d58bce0cb3f377)

- “向量、曲线与空间几何”重编为矢量与投影、移动基、有向积分微元三讲。原文件为 output/book/大学物理中的数学方法.tex。
- 涉及速度约束与标架微分的两讲主要选编 output/book/运动和静力进阶/main.tex 中“运动关联进阶”和“曲线与三维运动”。
- 三维角动量、惯量张量、欧拉角及进动的实例主要选编 output/latex/动力学综合_手写讲义修订版/lecture6.tex。
- 本册另行撰写互易基、并矢、有限转动、转动次序、瞬时螺旋轴、界面波矢及配套例题与练习，另写棱镜几何光学专题及偏轴转环力学综合讲。

## 与一轮 61 讲理论合订本的教学对照

- 运动学第三讲《运动约束与速度关联》的“绳长方程中的每一段”“活动滑轮的平均关系”先按直段、包绕弧段列长，再解释端点速度与绳端速度投影。原讲例“沿斜壁移动的滑轮”明确忽略滑轮尺寸。本册第五讲在“多变量约束的连续求导”后写入“绳在有限半径滑轮上怎样换切点”，以圆轮上两段直绳及一段变长包弧，分别求导至速度、加速度，然后从单位切向解释速度平方项。集中练习“牵引端绕轮心转动”让牵引端转向而直绳保持原长，求悬绳端位移、速度与加速度。有限半径的两组题、计算和四幅图均为本册新编。[运动学第三讲理论原稿](https://github.com/xingxidong/physics-olympiad-lectures/blob/64c83c47c778eebd92cb795d02d58bce0cb3f377/output/%E8%BF%90%E5%8A%A8%E5%AD%A6/latex/03_%E8%BF%90%E5%8A%A8%E7%BA%A6%E6%9D%9F%E4%B8%8E%E9%80%9F%E5%BA%A6%E5%85%B3%E8%81%94/theory.tex) [运动学第三讲例题](https://github.com/xingxidong/physics-olympiad-lectures/blob/64c83c47c778eebd92cb795d02d58bce0cb3f377/output/%E8%BF%90%E5%8A%A8%E5%AD%A6/latex/03_%E8%BF%90%E5%8A%A8%E7%BA%A6%E6%9D%9F%E4%B8%8E%E9%80%9F%E5%BA%A6%E5%85%B3%E8%81%94/examples.tex)
- 第七讲例“绕竖直直径旋转的圆环”承担穿心轴装置的平衡分支、临界势阱教学。第九讲原来重复分支计算的练习已改为“临界转速下，微小偏轴怎样移动平衡点”。学生从第九讲的偏轴切向方程求立方根响应和偏轴后的微振频率，两幅图重绘。本题是本册自编的跨讲延伸。

## 编译

在本目录用带有中文字体 Fandol、ctex 和 TikZ 的 TeX Live 环境运行以下命令。第一遍建立图号，后两遍收敛目录和交叉引用。全部图直接写在各讲 TeX 文件中。

```sh
xelatex -interaction=nonstopmode -halt-on-error main.tex
xelatex -interaction=nonstopmode -halt-on-error main.tex
xelatex -interaction=nonstopmode -halt-on-error main.tex
```
