//这里是sobEDA和sobEDAw的核心计算逻辑
//参考网址：http://sobereva.com/685 参考文章：https://doi.org/10.1021/acs.jpca.3c04374
//不熟悉的代码也会注释，注释可能会较多
//先根据图16讲讲如何描述这四个态，用密度矩阵D来描述
//1. 片段，就是独立的SCF收敛即可
//2. 前分子态，直接用片段的密度矩阵加和即可
//3. 冻结态，难点在此，G=前分子轨道系数*前分子密度矩阵*前分子轨道系数来描述重叠程度
//Cf=G^-1/2*Cp 严格正交化得到这个Cf， 
//4. 最终态，就是整体的SCF收敛即可
use ndarray::Array2;
use rswfn::base::{Atoms, Basis, Mole};
use rswfn::qmcal::ks::RKS;
use rswfn::rsbse;
use rswfn::rsint::{Engine, RsInt};
use crate::config::{BasisSource, Config};
use crate::scf::{self, Energies, Evaluator, HARTREE2KCAL};
use crate::xc;
//这里先定义一个分子片段
#[derive(Clone, Debug)]
pub struct Fragment {
    pub charge: i32,        //片段电荷
    pub mult: i32,          //片段自旋多重度
    pub atoms: Vec<usize>,  //片段原子编号
}
//这里是单个分子片段的能量计算结果
#[derive(Clone, Debug)]
pub struct FragmentEnergy {
    pub ele: f64,           //电子能量
    pub nn: f64,            //核-核排斥能
    pub total: f64,         //总能量
    pub natm: usize,        //片段原子数
    pub niter:usize,        //SCF迭代次数
}
// 这里是sobEDA计算结果的定义
#[derive(Clone, Debug, Default)]//Default默认值0
pub struct EdaResult {
    pub e_els: f64,         //静电能        由核-核排斥+电子-电子排斥+电子-核吸引能组成
    pub e_xc: f64,          //交换能        
    pub e_rep: f64,         //Pauli排斥能   冻结态的能量-前分子的能量
    pub e_orb: f64,         //轨道相互作用能 总能量- 冻结态的能量
    pub e_dftc: f64,        //DFT相关能
    pub e_dc: f64,          //色散校正能
    pub e_int: f64,         //总相互作用能
    pub xc : f64,           //总交换-互斥能，把上面的交换能，DFT相关能，色散校正能加起来
    pub e_promol: f64,      //前分子的能量
    pub e_frozen: f64,      //冻结态的能量
    pub e_final: f64,       //最终态的能量
    pub e_frags: f64,       //片段能量之和
    pub frags: Vec<FragmentEnergy>, //片段
    pub d_kin: f64,         //动能之差，应约等于0
    pub d_ne: f64,          //准分子态与片段的和的电子-电子排斥之差
    pub d_j: f64,           //库伦项之差
    pub d_nn: f64,          //核-核排斥之差
    pub level: String,      //计算级别描述
    pub cp: bool,           //片段是否用整个分子的基函数
    pub natm: usize,        //总原子数
    pub nfrag: usize,       //总片段数
    pub converged: bool,    //SCF是否收敛
    pub nato: usize,        //基函数的个数
}
impl EdaResult { //单位的转化，转化为Kcal/mol
    pub fn kcal(&self,x: f64) -> f64{
        x * HARTREE2KCAL
    } 
}
//12.3日先写到这里，后面我先写scf.rs，12.8接着写
//打算先分片段，写个fragment.txt来分片段，这里读取例：
//2 片段总数
//0 1 第一个片段的电荷与自旋多重度
//1-3 第一个片段的原子序数
//0 2 第二个片段的电荷与自旋多重度以此类推
pub fn read_fragments(path: &str, natm: usize) -> Result<Vec<Fragment>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("读取 {path} 失败：{e}"))?;
    let lines: Vec<&str> = text //读取文件内容，按行分割，并去掉注释空白等内容
        .lines()
        .map(|l| l.split('#').next().unwrap_or("").trim())
        .filter(|l| !l.is_empty())
        .collect();
    if lines.is_empty() {
        return Err("fragment.txt 为空".into());
    }
    let n: usize = lines[0]     //读取第一行，得到总片段数
        .parse() 
        .map_err(|_| "fragment.txt 首行应为片段数".to_string())?;
    if lines.len() < 1 + 2 * n {   //每个片段得两行才行
        return Err(format!("fragment.txt 需要 {n} 组「电荷/多重度 + 原子列表」"));
    }
    let mut frags = Vec::with_capacity(n);  //装片段结果
    for i in 0..n {                 //每个片段的两行信息
        let head: Vec<&str> = lines[1 + 2 * i].split_whitespace().collect();
        if head.len() < 2 {
            return Err(format!("第 {} 个片段缺少「电荷 自旋多重度」", i + 1));
        }                           //读取片段电荷与自旋多重度
        let charge: i32 = head[0].parse().map_err(|_| "片段电荷不是整数".to_string())?;
        let mult: i32 = head[1]
            .parse()
            .map_err(|_| "片段自旋多重度不是整数".to_string())?;
        let mut atoms = Vec::new();   //读取该片段的原子序数
        for tok in lines[2 + 2 * i].split(',') {
            let tok = tok.trim();
            if tok.is_empty() {
                continue;
            }                         //处理连字符例如1-3
            if let Some((a, b)) = tok.split_once('-') {
                let a: usize = a.trim().parse().map_err(|_| format!("无法解析原子范围 {tok}"))?;
                let b: usize = b.trim().parse().map_err(|_| format!("无法解析原子范围 {tok}"))?;
                for k in a..=b {      //把范围内的原子全加进去例如1，2，3
                    atoms.push(k - 1); //原子是从1开始编号，但是rust是从0，所以要减一
                }
            } else {                  //处理单个原子编号例如1
                let k: usize = tok.parse().map_err(|_| format!("无法解析原子序号 {tok}"))?;
                atoms.push(k - 1);
            }
        }                             //原子编号不能超过总原子数
        if atoms.iter().any(|&a| a >= natm) {
            return Err(format!(
                "第 {} 个片段引用了不存在的原子（体系共 {natm} 个）",
                i + 1
            ));
        }           //最后打包进大盒子里
        frags.push(Fragment { charge, mult, atoms });
    }
    let mut seen = vec![0usize; natm]; //每个原子必须只出现一次，不能1号原子即是片段A，又是片段B
    for f in &frags {
        for &a in &f.atoms {
            seen[a] += 1;
        }
    }
    if seen.iter().any(|&c| c != 1) {
        return Err("所有片段的原子并集必须恰好等于整个体系，且不能重复".into());
    }
    Ok(frags)
}   
fn build_full_mole(cfg: &Config) -> Result<(Mole, &'static str), String> {
    let m = Mole::from_file(&cfg.xyz); //从xyz文件读取分子
    if m.atoms.atoms.is_empty() {
        return Err(format!("从 {} 没有读到任何原子", cfg.xyz));
    }
    let atoms = m.atoms;
    let basis = match cfg.basis_source() { //读取基组情况A：给了个名字如（"6-31g(d,p)"）,那就去库里的字典找
        BasisSource::Name(name) => rsbse::from_name(&name, &atoms).ok_or_else(|| {
            format!(
                "rswfn 内置基组不含 \"{name}\"（可用：6-31g(d,p)/def2-svp/sto-3g，\
                 或自带：6-31+g(d,p)/6-311+g(2d,p)/6-311g(d)/def2-tzvp）"
            )
        })?, //情况B:选了我们打包在程序里的硬编码文本
        BasisSource::Text(text) => rsbse::from_text(text, &atoms)
            .ok_or_else(|| format!("解析自带基组文本失败：{}", cfg.basis))?,
        BasisSource::File(path) => {//情况C:给了个外部路径，去硬盘上读那个文件
            rsbse::from_file(&path, &atoms).ok_or_else(|| format!("解析基组文件 {path} 失败"))?
        }
    };//判断基组是哪个球谐还是笛卡尔
    let form = if basis.int_form() == "car" { "car" } else { "sph" };
    Ok((Mole::new(atoms, Some(basis), None), form))//得到一个完整的分子信息
}//12/10日写到这里，12/11日继续
//构造幽灵原子的分子
//因为底层的库（Atoms::new）如果遇到核电荷为 0 的原子，
//会直接崩溃（panic）。所以必须先按真实的原子建好，再去修改。
fn ghost_mole(full: &Mole, keep: &[bool]) -> Mole {
    let atoms = &full.atoms.atoms; //提取分子核电荷，坐标，电荷
    let zs: Vec<usize> = atoms.iter().map(|a| a.nuc).collect();
    let xyz: Vec<[f64; 3]> = atoms.iter().map(|a| a.xyz).collect();
    let crgs: Vec<f64> = atoms.iter().map(|a| a.crg).collect();
    let mut m = Atoms::new(&zs, &xyz, &crgs); //建一个完整的分子先
    let mut nele = 0usize; //挨个检测原子，如果判断是幽灵，把它核电荷与真实电荷设为0
    for (i, a) in m.atoms.iter_mut().enumerate() {
        if !keep[i] {
            a.nuc = 0;
            a.crg = 0.0;
        } else {
            nele += zs[i];  //不是幽灵 加上去核电荷算电子数
        }
    }
    m.neles = [nele.div_ceil(2), nele / 2]; //更新一下电子数
    Mole::new(m, full.basis.clone(), None)  //返回一个幽灵分子
}
/// 每个原子拥有哪些原子轨道下标
fn atom_aos(basis: &Basis, form: &str, natm: usize) -> Vec<Vec<usize>> {
    let shls = &basis.shls;    //拿到所有基组
    let uplo = shls.uplo(form);   //拿到每个壳层在全局矩阵的起始与结束行
    let mut out = vec![Vec::new(); natm]; //准备一个类似花名册一样的东西，给原子空位
    for s in 0..shls.len() {      //遍历每个壳层
        let a = shls.get(s).atm;  //拿到壳层所属的原子
        let [u, l] = uplo[s];     //拿到壳层在全局矩阵的起始与结束行
        for i in u..l {
            out[a].push(i);       //把该轨道的行数，登记到原子的名下
        }
    }
    out
} //12/11日写到这里，12/12日继续
/// 运行 sobEDA
pub fn run_eda(cfg: &Config) -> Result<EdaResult, String> {
    let (func, exact_x) = xc::resolve(&cfg.functional)?;//传入泛函得到精确交换系数
    let (full, form) = build_full_mole(cfg)?;           //取分子坐标与基组
    let natm = full.atoms.atoms.len();
    let frags = read_fragments(&cfg.fragment, natm)?;   //读取片段
    let rks = RKS::with_grid(&full, cfg.radial, cfg.angular, func);//初始化RKS生成格点
    let rint = RsInt::new(&full);                                  //初始化单电子积分引擎
    let [smat, tmat, _] = rint.mat1e([1, 1, 1], &form);    //计算重叠与动能
    let nato = smat.nrows();                          //有几个基函数-原子轨道
    let engine = Engine::new(&full, &form, 1.0e-11, 8 * 1024 * 1024 * 1024);//初始化双电子积分
    let ev = Evaluator {
        rks: &rks,
        engine: &engine,
        tmat: &tmat,
        smat: &smat,
        func,
        exact_x,
    };
    eprintln!(        
        "体系 {} 原子 / {} 片段，AO 数 {}，格点 {}（{}×{}）",
        natm,
        frags.len(),
        nato,
        rks.ngrid,
        cfg.radial,
        cfg.angular
    );
    let vne_full = rint.mat1e([0, 0, 1], &form)[2].clone(); //计算核-电子吸引矩阵
    let nn_full = full.atoms.nuc_eng();                     //计算核-核排斥矩阵
    let aos_of_atom = atom_aos(full.basis.as_ref().expect("basis"), &form, natm);//第几个轨道属于哪个原子
    let zs_all: Vec<usize> = full.atoms.atoms.iter().map(|a| a.nuc).collect();//提取所有原子得核电荷数
    //各片段
    let mut frag_results = Vec::with_capacity(frags.len());              //装片段能量
    let mut cocc_all: Vec<Array2<f64>> = Vec::with_capacity(frags.len());//装片段轨道系数
    let mut d_promol = Array2::<f64>::zeros((nato, nato));               //准备存“准分子态”的密度
    let mut frag_energies: Vec<Energies> = Vec::with_capacity(frags.len());//装各种能量项
    let mut converged = true;                                             //每个片段收敛情况
    for (i, f) in frags.iter().enumerate() {  //遍历每个片段
        if f.mult != 1 {                     //判断自旋多重度，只支持单线态
            return Err(format!(              
                "片段 {} 的自旋多重度为 {}；本版只实现闭壳层（多重度 1）",
                i + 1,
                f.mult
            ));
        }
        let mut keep = vec![false; natm];       //造一个数组全填false
        for &a in &f.atoms {                    
            keep[a] = true;     //把属于当前片段的原子标记为true
        }
        let fm = ghost_mole(&full, &keep); //基函数都在，但是只保留本片段的核电荷叫其“幽灵分子”
        let vne_f = RsInt::new(&fm).mat1e([0, 0, 1], &form)[2].clone();//算这个幽灵分子的电子-核吸引能
        let nn_f = fm.atoms.nuc_eng();       // 算这个幽灵分子的核-核排斥能
        let zsum: i32 = f.atoms.iter().map(|&a| zs_all[a] as i32).sum();//电子数按真实核电荷算，幽灵原子不贡献
        let nelec = zsum - f.charge;         //总电子数-片段电子数
        if nelec <= 0 || nelec % 2 != 0 {    //闭壳层要求正的偶数
            return Err(format!(
                "片段 {} 的电子数为 {nelec}，闭壳层要求正的偶数",
                i + 1
            ));
        }
        let mut sub_vec: Vec<usize> = Vec::new(); // 不做 CP 时，变分空间限制在本片段自己的原子轨道上
        if !cfg.cp {                            //如果关了CP
            for &a in &f.atoms {
                sub_vec.extend_from_slice(&aos_of_atom[a]);// 把当前片段拥有的所有基函数的编号收集起来
            }
            sub_vec.sort_unstable();           //排个序
        }
        let sub = if cfg.cp { None } else { Some(sub_vec.as_slice()) };//关了传Some子空间索引，没关传None全空间变分
        let res = scf::scf(     //跑自洽场
            &ev,
            &vne_f,
            nelec as usize,
            sub,
            None,
            cfg.max_iter,
            cfg.tol,
            cfg.verbose,
        );
        if !res.converged {
            converged = false;
            eprintln!("警告：片段 {} 的 SCF 未收敛（ΔE = {:.2e}）", i + 1, res.delta);
        }

        let en = ev.energies(&res.dmat, &vne_f, nn_f);//用片段算完的密度矩阵算各种能量
        frag_energies.push(en);           //把能量存盒子
        cocc_all.push(res.cocc.clone());  //把轨道系数存盒子
        // 准分子态密度 = 各片段密度之和
        d_promol = d_promol + &res.dmat;
        frag_results.push(FragmentEnergy {
            ele: en.total() - nn_f,
            nn: nn_f,
            total: en.total(),
            natm: f.atoms.len(), //片段原子数
            niter: res.niter,
        });
    }
    //准分子态
    let e_promol = ev.energies(&d_promol, &vne_full, nn_full); //得到“前分子态”能量
    //12.12写到这里，12.13继续 冻结态（Löwdin 正交化） 这里理解花了挺久，有点小难度
    let total_cols: usize = cocc_all.iter().map(|c| c.ncols()).sum();//总共几个占据轨道
    let mut cocc_stack = Array2::<f64>::zeros((nato, total_cols));//准备个行数所有基函数，列数总轨道数的矩阵
    let mut col = 0;        //定义指针便于记录
    for c in &cocc_all {    //遍历每个片段的轨道系数
        let w = c.ncols();  //当前片段轨道数
        cocc_stack          //把该片段的小矩阵塞进大矩阵里
            .slice_mut(ndarray::s![.., col..col + w])
            .assign(c);
        col += w;           //指针后移
    }
    let cocc_frozen = scf::lowdin_orthogonalize(&cocc_stack, &smat);//正交化，见公式（17）
    let d_frozen = scf::density_from_coefs(&cocc_frozen); //得到新的密度矩阵
    let e_frozen = ev.energies(&d_frozen, &vne_full, nn_full); //得到“冻结态”能量
    //最终态（以冻结态为初猜）
    let nelec_tot: usize = frags
        .iter()
        .map(|f| {         //计算总电子数
            let z: i32 = f.atoms.iter().map(|&a| zs_all[a] as i32).sum();
            (z - f.charge) as usize //核电荷数-片段电荷数 得该片段电子数
        })
        .sum();
    let final_res = scf::scf( //最终态跑个自洽场
        &ev,                //上面搭好的
        &vne_full,
        nelec_tot,
        None,               //不分片段了
        Some(&d_frozen),    //用冻结态密度矩阵做初猜
        cfg.max_iter,
        cfg.tol,
        cfg.verbose,
    );
    if !final_res.converged {
        converged = false;
        eprintln!("警告：最终态 SCF 未收敛（ΔE = {:.2e}）", final_res.delta);
    }
    let e_final = ev.energies(&final_res.dmat, &vne_full, nn_full);//算“最终态”能量
    //EDA重要的一步做差 
    let sum_frag = frag_energies.iter().fold(Energies::default(), |mut acc, e| {
        acc.e_kin += e.e_kin;       //孤立片段的能量都加起来
        acc.e_ne += e.e_ne;
        acc.e_j += e.e_j;
        acc.e_x_hf += e.e_x_hf;
        acc.e_xc += e.e_xc;
        acc.e_nn += e.e_nn;
        acc
    }); //下面用前分子态的各项能量-孤立片段总和的各项能量
    let d_kin = e_promol.e_kin - sum_frag.e_kin;
    let d_ne = e_promol.e_ne - sum_frag.e_ne;
    let d_j = e_promol.e_j - sum_frag.e_j;
    let d_nn = e_promol.e_nn - sum_frag.e_nn;
    let d_xc = e_promol.e_xc_all() - sum_frag.e_xc_all();
    let e_els = d_ne + d_j + d_nn;                   //算静电能
    let e_rep = e_frozen.total() - e_promol.total(); //算排斥能
    let e_orb = e_final.total() - e_frozen.total();  //算轨道能
    let e_int = e_els + d_xc + e_rep + e_orb;        //最终目的，可算得到了EDA
    let level = format!(               //输出计算级别，例如B3LYP/6-31G 方法+基组
        "{}/{}{}",
        cfg.functional,
        cfg.basis,
        if cfg.cp { " w.CB" } else { "" }
    );
    Ok(EdaResult {
        e_dftc: 0.0,      // 第一版不拆分交换/相关
        e_dc: 0.0,        // 第一版未加 D3 色散
        xc: d_xc,         // 交换+相关，不含 Pauli
        e_els,
        e_xc: d_xc,
        e_rep,
        e_orb,
        e_int,
        e_promol: e_promol.total(),
        e_frozen: e_frozen.total(),
        e_final: e_final.total(),
        e_frags: frag_results.iter().map(|f| f.total).sum(),
        frags: frag_results,
        d_kin,
        d_ne,
        d_j,
        d_nn,
        level,
        cp: cfg.cp,
        natm,
        nfrag: frags.len(),
        converged,
        nato,
    })
}
//12/13日写完，先写到这里，下面写main.rs
//不认识的rust代码
//.filter 是过滤掉空行，空的扔了
