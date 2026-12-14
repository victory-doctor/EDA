//! 命令行入口 12.14开始
use std::process::ExitCode;
use eda::{run_eda, Config};
use eda::scf::HARTREE2KCAL;
fn usage() {           //cargo run 打印使用教程
    println!(
        r#"sobEDA 第一版（只到总相互作用能，不含色散）
用法:
  eda-first <system.xyz> <fragment.txt> [选项]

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
示例:
  eda-first examples/H2O-NH3/system.xyz examples/H2O-NH3/fragment.txt -b "6-311+g(2d,p)" --cp
"#
    );
}
fn take(args: &[String], i: &mut usize) -> String { //这里来解析Cli 每个字段 没有字段了就返回空字符串“”
    *i += 1;
    args.get(*i).cloned().unwrap_or_default()
}       
fn main() -> ExitCode {                    // 返回退出状态码（0表示成功，非0表示出错）
    let args: Vec<String> = std::env::args().skip(1).collect(); //获取命令行参数，skip(1)表示跳过第一个参数（程序名）
    if args.is_empty() {                   //如果参数为空，则打印使用教程并返回错误码1
        usage();
        return ExitCode::from(1);
    }
    let mut cfg = Config::default();       //创建一个默认的Config对象
    let mut positional: Vec<String> = Vec::new();  //创建一个去掉-的纯文本路径
    let mut i = 0;            //参数索引
    while i < args.len() {           //遍历用户cli输入的参数
        let a = args[i].clone(); 
        match a.as_str() {           //用户敲了-h --help 就打印使用教程并返回退出码0
            "-h" | "--help" => {
                usage();
                return ExitCode::SUCCESS;
            }
            "-f" | "--functional" => cfg.functional = take(&args, &mut i), //用户敲了-f --functional 来指定泛函
            "-b" | "--basis" => cfg.basis = take(&args, &mut i),       //用户敲了-b --basis 来指定基组
            "--cp" => cfg.cp = true,          //用户敲了--cp 来指定片段是否使用复合物基函数
            "--no-cp" => cfg.cp = false,      
            "--grid" => {                     //用户敲了--grid 75，194来指定径向/球面格点
                let v = take(&args, &mut i);   // 抓取后面的 "75,194"
                let p: Vec<&str> = v.split(',').collect();// 按逗号切开，变成 ["75", "194"]
                if p.len() != 2 {              // 参数写错了，直接退回
                    eprintln!("错误：--grid 需要形如 75,194");
                    return ExitCode::from(1);
                }
                cfg.radial = p[0].trim().parse().unwrap_or(75);   //把字符串转为数字，如果用户输入abc，则直接采用默认值
                cfg.angular = p[1].trim().parse().unwrap_or(194);
            }
            "--maxiter" => cfg.max_iter = take(&args, &mut i).parse().unwrap_or(80),//用户敲了--maxiter 80来指定SCF 最大迭代
            "--tol" => cfg.tol = take(&args, &mut i).parse().unwrap_or(1.0e-9),//用户敲了--tol 1e-9来指定SCF 收敛阈值
            "-v" | "--verbose" => cfg.verbose = true,    //是否打印输出日志
            other if other.starts_with('-') => {   //防呆设计，防止用户敲了个不是上面设定的命令
                eprintln!("错误：未知选项 {other}");
                return ExitCode::from(1);
            }
            _ => positional.push(a), //如果用户输入的不是命令，而是路径，则直接加入positional
        }           
        i += 1;// 因为如果是 "-f pbe0"，take 函数内部已经把 i 挪到了 "pbe0"，这里 +1 刚好跳到下一个新选项。如果是 "--cp"，它后面没跟值，take 没动，这 +1 就正好略过 "--cp" 本身。
    }
    if positional.len() != 2 {  //检查文件路径是不是一个xyz一个fragment
        eprintln!("错误:需要两个位置参数:system.xyz 和 fragment.txt");
        usage();
        return ExitCode::from(1);
    }                                  //把上面路径塞进Config对象里
    cfg.xyz = positional[0].clone();
    cfg.fragment = positional[1].clone();
    match run_eda(&cfg) {      //eda开始计算，计算成功返回EdaResult，失败返回Error
        Ok(r) => {
            print_report(&r);
            if r.converged {      //如果自洽场收敛了，返回0，不收敛返回1
                ExitCode::SUCCESS
            } else {              
                ExitCode::from(2)
            }
        }
        Err(e) => {       //如果计算出错，打印错误信息并返回1
            eprintln!("错误：{e}");
            ExitCode::from(1)
        }
    }
}
fn print_report(r: &eda::eda::EdaResult) { //下面打印信息就不注释了，很简单
    let k = |x: f64| x * HARTREE2KCAL;
    println!();
    println!("===================================================================================================");
    println!(" EDA （不含色散校正）");
    println!("===================================================================================================");
    println!(" 体系     : {} 个原子，{} 个片段", r.natm, r.nfrag);
    println!(" 计算级别 : {}", r.level);
    println!(" AO 数    : {}", r.nato);
    println!(" SCF 收敛 : {}", if r.converged { "是" } else { "否" });
    println!();
    println!(" 各片段能量(Hartree)");
    for (i, f) in r.frags.iter().enumerate() {
        println!(
            "   片段 {} : {:>2} 原子   E = {:>16.8}   ({} 次迭代)",
            i + 1,
            f.natm,
            f.total,
            f.niter
        );
    }
    println!("   合计                       E = {:>16.8}", r.e_frags);
    println!();
    println!(" 各中间态总能量(Hartree)");
    println!("   片段和            {:>16.8}", r.e_frags);
    println!("   准分子态          {:>16.8}", r.e_promol);
    println!("   冻结态            {:>16.8}", r.e_frozen);
    println!("   最终态            {:>16.8}", r.e_final);
    println!();
    println!(" 自检（理论上严格为 0,不接近 0 说明有 bug)");
    println!("   ΔT(准分子态 - 片段和) = {:>12.3e}   动能不变，恒等式", r.d_kin);
    println!(
        "   加和 - ΔE_int          = {:>12.3e}   各成分必须闭合",
        r.e_els + r.e_xc + r.e_rep + r.e_orb - r.e_int
    );
    println!(
        "   E_final - 片段和 - ΔE_int = {:>9.3e}   总账要平",
        r.e_final - r.e_frags - r.e_int
    );
    println!();
    println!(" 能量分解(kcal/mol)");
    println!("   静电        ΔE_els  = {:>10.2}", k(r.e_els));
    println!("   交换+相关   ΔE_xc   = {:>10.2}", k(r.e_xc));
    println!("   Pauli 斥力  ΔE_rep  = {:>10.2}", k(r.e_rep));
    println!("   轨道作用    ΔE_orb  = {:>10.2}", k(r.e_orb));
    println!("   ------------------------------------");
    println!("   总相互作用  ΔE_int  = {:>10.2}", k(r.e_int));
    println!();
    println!(" 注意：本版未加 D3 色散,ΔE_int 比完整 sobEDA 偏正（少掉 E_dc 这一项）");
    println!("       基准算例 H₂O···NH₃:本版 -6.33,完整版 -7.17,差值 -0.84 即 E_dc");
    println!("  可以看examples,文章算的数据对比");
    println!("==================================================================================================================");
}
//12.14完成，完成时很多bug，用AI-dsh修复了下，过程见dsh聊天记录。