# 高等数学的编写与编译

本册以董兴习《物理竞赛二轮讲义》“微积分进阶”的 176 × 250 毫米开本、按讲组织的数学推导和题设图／解题图为版式参考。

第一至四讲由原仓库同名分册重编。第一讲另写量纲分析、切线迭代与返回时刻；第五讲“从离散过程到极限”、第六讲“路径的变化与驻值”、第七讲“从下滑计时反求轨道”及其中各题、题图和过程图均为本套讲义增写。

- [原四讲正文与可编辑配图，固定版本](https://github.com/xingxidong/physics-olympiad-round2-lectures/tree/482b6acf3eea5d3878234b25ab0a12da7b2c7b2a/output/book/微积分进阶)
- 总入口是 main.tex。以安装了 ctex、Fandol、TikZ 和 AMS 数学宏包的 TeX Live 环境，从该文件所在目录连续执行两次 `xelatex main.tex`。每幅图的 TikZ 指令紧邻相应题目或解答。

第二讲的状态积分、水缸泄水例与有限到达练习，对照一轮合订本《微积分》第四讲《微分方程与物理应用》的“平衡值能否在有限时间到达”及例 4“容器泄流”。本册增写分层用时、液面刻度及含黏性与出口动能两项水头的末段推导。[固定版本讲稿](https://github.com/xingxidong/physics-olympiad-lectures/tree/64c83c47c778eebd92cb795d02d58bce0cb3f377/output/微积分/latex/04_微分方程与物理应用)
