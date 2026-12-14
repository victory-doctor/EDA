自行cargo run 也会给出该教程
sobEDA 只到总相互作用能，不含色散
用法:
  cargo run --release -- <system.xyz> <fragment.txt> [选项]
选项:
  -f, --functional <名>    泛函:b3lyp(默认)/blyp/bp86/pbe/pbe0/svwn5
  -b, --basis <名或路径>   基组:6-31+g(d,p)、6-311+g(2d,p)、6-311g(d)、
                           def2-tzvp,或 rswfn 内置的 6-31g(d,p)/def2-svp/sto-3g
      --cp / --no-cp       片段是否使用复合物基函数（默认 --cp)
      --grid <nr,na>       径向/球面格点，默认 75,194
      --maxiter <n>        SCF 最大迭代，默认 80
      --tol <x>            SCF 收敛阈值，默认 1e-9
  -v, --verbose           打印 SCF 迭代过程
  -h, --help              显示本帮助
  ## 怎么跑
```bash
cargo build --release
Windows 下也可以直接：
```bash
cargo run --release -- examples/H2O-NH3/system.xyz examples/H2O-NH3/fragment.txt -b "6-311+g(2d,p)" --cp
```                      分子                            片段                     