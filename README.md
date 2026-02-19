# SCF Output Parser (Fortran 90)

将DFT计算程序的SCF迭代输出文件解析为gnuplot可用的数据表格式。

## 编译

```bash
gfortran -O2 -o scf_parser scf_parser.f90
# 或使用 Makefile:
make
```

## 使用

```bash
./scf_parser input.out                   # 输出默认为 scf_data.log
./scf_parser input.out my_output.log     # 指定输出文件名
```

## 解析逻辑

1. 识别 `calculate potential` ... `One SCF use: xxx s` 包裹的每个SCF块
2. 跳过块内起始的NONSCF阶段（无 `Ef(eV)=` 输出的迭代）
3. 从出现 `Ef(eV)=` 的正式SCF迭代开始，提取所有数值信息
4. SCF块之间以空行分隔（gnuplot可据此分段绘图）

## 输出列说明

| 列号 | 字段 | 含义 |
|------|------|------|
| 1 | SCF_block | SCF块编号 |
| 2 | iter | 块内迭代号 |
| 3 | global_iter | 全局累计迭代号 |
| 4 | CG_time | CG求解器用时(s) |
| 5 | Ef(eV) | 费米能 |
| 6 | dvE | dvE |
| 7 | dvE_diff | dvE(n)-dvE(n-1) |
| 8 | dv_ave | dv_ave |
| 9 | drho_tot | drho_tot |
| 10 | err_ug | err of ug |
| 11 | Ewald | Ewald能 |
| 12 | Alpha | Alpha能 |
| 13 | E_extV | 外势能 |
| 14 | E_NSC | 非自洽能 |
| 15 | E[-rho*V_Hxc] | E[-rho*V_Hxc] |
| 16 | E_Hxc | Hartree+XC能 |
| 17 | -TS | 熵项 |
| 18 | E_tot(eV) | 总能 |
| 19 | E_ion | 离子能 |
| 20 | E_coul | 库伦能 |
| 21 | E_xc | 交换关联能 |
| 22 | Ewald+Hart+ion | Ewald+Hartree+ion总和 |
| 23 | v0 | ave(vtot) |
| 24 | SCF_wall_time | 该SCF块总墙钟时间(s) |

## gnuplot绘图

```bash
# 修改 plot_scf.gp 中的 datafile 变量指向你的输出文件
gnuplot plot_scf.gp
```

示例绘图命令：
```gnuplot
# 总能收敛曲线
plot "scf_data.log" using 3:18 with linespoints title "E_{tot}"

# 收敛指标（对数坐标）
set logscale y
plot "scf_data.log" u 3:(abs($9)) w lp t "drho", \
     "" u 3:(abs($10)) w lp t "err(ug)"

# 按SCF块分段绘图（空行自动分段）
plot "scf_data.log" using 2:18 with linespoints title "E_{tot} per block"
```
