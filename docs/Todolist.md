## 画图待办
1. 无早停、简易早停、DAI
2. 不同delta对比
3. BP收敛性（先把这个做了）
4. 多条算法曲线对比（要能够自行修改绘制配置：画哪几个算法，一个算法对比哪几个参数）

## 算法待办
1. bp-osd的接入
2. 在当前bp的基础上，flooding-->适配BB码的分层调度，完了之后统计迭代次数，肯定减少。

11.29
1. ./results/A2/analysis.md   
2. 验收上次的任务

问题：
*candidate_limit，难道不是2^delta吗？*
delta
  ↓
2^delta
  ↓
Trellis state_count
  ↓
必须 <= state_limit

Trellis + SLVA
  ↓
candidate #1
candidate #2
candidate #3
...
  ↓
最多 candidate_limit 个