# sobEDA

> 注意：sobEDA 只计算到总相互作用能，**不含色散**。

## 编译

在项目根目录（含 `Cargo.toml`）执行：

```bash
cargo build --release
```

## 用法

```text
cargo run --release -- <system.xyz> <fragment.txt> [选项]
```

- `<system.xyz>`：体系结构文件路径
- `<fragment.txt>`：片段定义文件路径
- `[选项]`：可选参数，见下表

## 选项

| 选项 | 说明 |
| --- | --- |
| `-f, --functional <名>` | 泛函：`b3lyp`（默认）/ `blyp` / `bp86` / `pbe` / `pbe0` / `svwn5` |
| `-b, --basis <名或路径>` | 基组：`6-31+g(d,p)`、`6-311+g(2d,p)`、`6-311g(d)`、`def2-tzvp`，或 rswfn 内置的 `6-31g(d,p)` / `def2-svp` / `sto-3g` |
| `--cp` / `--no-cp` | 片段是否使用复合物基函数（默认 `--cp`） |
| `--grid <nr,na>` | 径向 / 球面格点，默认 `75,194` |
| `--maxiter <n>` | SCF 最大迭代次数，默认 `80` |
| `--tol <x>` | SCF 收敛阈值，默认 `1e-9` |
| `-v, --verbose` | 打印 SCF 迭代过程 |
| `-h, --help` | 显示帮助 |

## 示例

运行自带的 H2O–NH3 示例（Windows 下同样适用）：

```bash
cargo run --release -- examples/H2O-NH3/system.xyz examples/H2O-NH3/fragment.txt -b "6-311+g(2d,p)" --cp
```

自定义泛函与基组：

```bash
cargo run --release -- examples/H2O-NH3/system.xyz examples/H2O-NH3/fragment.txt \
  -f pbe0 -b def2-tzvp --no-cp -v
```

查看帮助：

```bash
cargo run --release -- --help
```

## 备注

- 运行前请先确认示例文件存在：`ls examples/H2O-NH3/`
- `--` 之后的参数才会传给程序，`--release` 是给 Cargo 的