//这里调用rswfn进行自洽场的计算 调用rswfn参考：https://docs.rs/rswfn/latest/rswfn/
//半参考rswfn的 /qmcalc/ks.rs
use ndarray::{Array1, Array2, ArrayView1, ArrayView2, Axis, s};
use rayon::prelude::*;
use rswfn::maths;
use rswfn::qmcal::diis::Diis;
use rswfn::qmcal::ks::RKS;
use rswfn::rsint::Engine;
use rswfn::rsxcs::{RsXcs, XcFunc};
pub const HARTREE2KCAL: f64 = 627.5094740631; //单位转换
//这里是DFT能量成分 见公式DFT总公式
#[derive(Clone,Copy,Debug, Default)]
pub struct Energies {
    pub e_kin: f64,           //动能
    pub e_ne: f64,            //核-电子吸引势能
    pub e_j: f64,             //电子-电子库伦势能
    pub e_x_hf: f64,          //HF交换能
    pub e_xc: f64,         //DFT交换能相关
    pub e_nn: f64,            //核-核排斥能
}
//总能量计算 （见公式2）
impl Energies {
    pub fn total(&self) -> f64 {
        self.e_kin + self.e_ne + self.e_j + self.e_x_hf + self.e_xc + self.e_nn
    }
    pub fn e_xc_all(&self) -> f64 {
        self.e_xc + self.e_x_hf
    }
}
// 格点上的密度与交换相关势
pub struct GridData {
    pub rho: Vec<f64>,        // 电子密度 ρ
    pub grad: Vec<[f64; 3]>,  // 密度梯度 ∇ρ
    pub sigma: Vec<f64>,      // 电子密度梯度的模平方 |∇ρ|²
    pub vrho: Vec<f64>,       // 交换相关能对电子密度的偏导∂E_xc/∂ρ
    pub vsigma: Vec<f64>,     // 交换相关能对电子密度梯度平方的偏导∂E_xc/∂σ
    pub e_xc: f64,            // 交换相关能
}
/// 密度矩阵求值器
pub struct Evaluator<'a> {
    pub rks: &'a RKS<'a>,      // 提供格点与 AO 格点取值
    pub engine: &'a Engine<'a>,// 双电子积分
    pub tmat: &'a Array2<f64>, // 动能矩阵
    pub smat: &'a Array2<f64>, // 重叠矩阵
    pub func: XcFunc,          // 泛函
    pub exact_x: f64,          // 精确交换系数
}
impl<'a> Evaluator<'a> {
    /// 由密度矩阵算格点上的各个量
    pub fn grid(&self, dmat: &Array2<f64>) -> GridData {
        let (rho, grad, sigma) = self.rks.calc_rho(dmat);                         //调用RKS传入密度矩阵得到电子密度三项（见公式4）
        let (zk, vrho, vsigma) = RsXcs::with_func(self.func).run(&rho, &sigma);//传入泛函与相关电子密度得到能量密度与交换相关能对电子密度与电子密度梯度的偏导
        let weits = &self.rks.weits; //这里取出格点体积大小
        let mut e_xc = 0.0;      //这里就循环所有网格点，计算交换相关能（见公式4）
        for p in 0..rho.len() {
            e_xc += zk[p] * rho[p] * weits[p];        //能量密度 电子数 体积权重
        }
        GridData { rho, grad, sigma, vrho, vsigma, e_xc }
    }
//12.3日写到这里 12.4日继续 下面传入格点数据计算交换相关势矩阵 这里容易忘我写个例子放入/tests里面
    pub fn xcmat(&self,g:&GridData)->Array2<f64> {
        let rks = self.rks;
        let n = rks.nato;                                        //这里取出N个基函数
        let ngrid = rks.ngrid;                                   //这里取出N个格点
        let nb = (1_000_000 / (8 * n.max(1))).clamp(128, 4096);  //这里防止格点过大，得到一个过大的矩阵，clamp将其限制在128-4096之间。
        let nchunk = ngrid.div_ceil(nb);                         //这里得到需要分块计算的块数，后续可以用.collect收集起来
        let parts: Vec<Array2<f64>> = (0..nchunk)                
            .into_par_iter()                                     //这里用rayon的并行迭代器，调用CPU多线程计算
            .map(|c| {                                           //这里是每个块的计算逻辑
                let p0 = c * nb;                                 //这里得到每个块的起始格点编号
                let p1 = ((c + 1) * nb).min(ngrid);              //这里得到每个块的结束格点编号
                let m = p1 - p0;                                 //终点-起点嘛，也就是到底这一块有多少网格点
                let chi = ArrayView2::from_shape((m, n), &rks.chi0[p0 * n..p1 * n]).expect("chi0");//这里就传入M个格点N个基函数 
                let mut v = Array2::<f64>::zeros((n, n));        //（公式见（5））
                let a: Vec<f64> = (p0..p1).map(|p| rks.weits[p] * g.vrho[p]).collect(); //这里得到M个格点上的交换相关能对电子密度的偏导
                let av = ArrayView1::from(&a[..]).insert_axis(Axis(1)); //这里将M个格点上的交换相关能对电子密度的偏导变成（M,1）的矩阵
                let xa = &chi * &av;                             //把每个网格点的‘权重分数’，乘到该网格点上的所有基函数值上去
                v += &xa.t().dot(&chi);                          //chi是m行格点n列基函数，av是m行1列，.t把m转置为了n行基函数m列格点，然后相乘
                for r in 0..3 {                                  //这里是对每个方向的梯度进行循环x,y,z
                    let b: Vec<f64> =
                        (p0..p1).map(|p| rks.weits[p] * g.vsigma[p] * g.grad[p][r]).collect(); //体积 对梯度的导数 当前方向的实际梯度值 即为该方向的贡献分
                    let bv = ArrayView1::from(&b[..]).insert_axis(Axis(1));  //和上面第一段一样
                    let xb = &chi * &bv;                                     
                    let mut dbuf = vec![0.0f64; m * n];      //这里是存储每个格点上的基函数值，这里用一维数组存储，方便后续转置
                    for q in 0..m {                                          //这里是对每个格点进行循环
                        let src = (p0 + q) * 3 * n + r * n;     //我的理解就是某个格点的x，y，z方向的N个基函数，算过的方向与格点可直接跳过
                        //为了方便理解rks.chi1[点0_x(共n个), 点0_y(共n个), 点0_z(共n个), 点1_x(共n个)...]
                        dbuf[q * n..(q + 1) * n].copy_from_slice(&rks.chi1[src..src + n]);//所以把r方向放一块
                    }
                    let dchi = ArrayView2::from_shape((m, n), &dbuf[..]).expect("chi1");//上面分好r后，这里把一维数组改成m行n列的矩阵
                    let mm = xb.t().dot(&dchi);  //转置后相乘
                    v.scaled_add(2.0, &mm);      //见公式（6），这里直接mm是左边那个，乘2算上右边的
                    v.scaled_add(2.0, &mm.t());  //转置得对称矩阵
                }
                v
            })
            .collect();          //这里把所有算好的块收集起来，得到一个Vec<Array2<f64>>，每个元素是一个块的交换相关势矩阵
        let mut out = Array2::<f64>::zeros((n, n));
        for p in parts {          
            out += &p;
        }
        out
    }
//12.4日写到这里 12.5日继续   下面是总能量求解器 给个密度直接求，先不迭代见公式（2）
 pub fn energies(&self, dmat: &Array2<f64>, vmat: &Array2<f64>, e_nn: f64) -> Energies { //这里传入密度矩阵，势矩阵，核排斥能
        let (jmat, kmat) = self.engine.jk(dmat);                          //这里用rswfn的库的代码， 传入密度矩阵和得到库伦矩阵和交换矩阵                                 
        let g = self.grid(dmat);               //这里是上面写好的grid，传入密度矩阵得到相关电子密度
        let mut e = Energies::default();
        e.e_kin = (dmat * self.tmat).sum();                                             
        e.e_ne = (dmat * vmat).sum();
        e.e_j = 0.5 * (dmat * &jmat).sum();
        e.e_x_hf = -0.25 * self.exact_x * (dmat * &kmat).sum();
        e.e_xc = g.e_xc;
        e.e_nn = e_nn;
        e
    }
}
//解决HC=SCE广义本征值方程 （子空间内解）
fn solve(fmat: &Array2<f64>, smat: &Array2<f64>, sub: Option<&[usize]>) -> (Vec<f64>, Array2<f64>) {//传入Fock矩阵和重叠矩阵，一个可用的子空间
    match sub {                                     //方便EDA计算，做片段计算或冻结密度时，必须严禁片段 A 的电子偷偷使用片段 B 的基函数
        None => {
            let x = maths::matrix_nhalf(smat);              // X=S^(-1/2) 对称正交化 直接用rswfn库的
            let (e, c) = maths::eigh(&x.dot(fmat).dot(&x)); //F'=X^T F X 得到了F'C'=C'E
            (e.to_vec(), x.dot(&c))                         //坐标换回来C'= X C 输出能量E和轨道系数C
        }
        Some(idx) => {                                      //对应传进来的sub索引数组
            let m = idx.len();                              //这里是子空间内解，所以先取出子空间的大小
            let mut fs = Array2::<f64>::zeros((m, m));      
            let mut ss = Array2::<f64>::zeros((m, m));
            for (a, &i) in idx.iter().enumerate() {         //这里把子空间内的基函数编号取出来，把大矩阵的子空间部分取出来
                for (b, &j) in idx.iter().enumerate() {     //新矩阵局部坐标的行a是.enumerate()的索引数组（0，1，2...） i老矩阵的全局坐标
                    fs[(a, b)] = fmat[(i, j)];             //b与a一样，j老矩阵的全局坐标
                    ss[(a, b)] = smat[(i, j)];
                }
            }
            let x = maths::matrix_nhalf(&ss);                //这里就不必多说，与全局空间一样，子空间
            let (e, c) = maths::eigh(&x.dot(&fs).dot(&x));
            (e.to_vec(), x.dot(&c))                          //最终返回能量与轨道系数
        }
    }
}
//子空间结果再返回全空间
fn expand_coefs(
    cmat:&Array2<f64>,    //上面计算的轨道系数
    nocc:usize,           //占据轨道数
    sub:Option<&[usize]>, //子空间索引
    nato:usize,           //总基函数数量
) -> Array2<f64> {
    let mut full = Array2::<f64>::zeros((nato, nocc));
    match sub {                                           //这里！宏作用到现在还没学懂
        None => full.assign(&cmat.slice(s![.., ..nocc])), //如果子空间为空，直接把轨道系数赋值给全空间，每一行都要，每一列只取前nocc列
        Some(idx) => {                                    //如果子空间不为空
            for (a, &i) in idx.iter().enumerate() {       
                for o in 0..nocc {                        //o历遍占据轨道
                    full[(i, o)] = cmat[(a, o)];
                }
            }
        }
    }
    full
}  
//12.5日写到这里 12.7日继续
//上面有了占据轨道，这里构造密度矩阵公式见（8）
fn density(cmat: &Array2<f64>, nocc: usize, sub: Option<&[usize]>, nato: usize) -> Array2<f64> {
    let full = expand_coefs(cmat, nocc, sub, nato);
    full.dot(&full.t()) * 2.0
}
// SCF 收敛后返回的东西
pub struct ScfResult {
    pub cocc: Array2<f64>,   // 全空间占据轨道系数 (nato, nocc)
    pub dmat: Array2<f64>,   // 收敛密度矩阵
    pub eps: Vec<f64>,       // 轨道能量
    pub ele_eng: f64,        // 电子能量
    pub converged: bool,
    pub niter: usize,
    pub delta: f64,
}
/// Löwdin（对称）正交化：G = CᵀSC，C' = C·G^(-1/2)
pub fn lowdin_orthogonalize(cocc: &Array2<f64>, smat: &Array2<f64>) -> Array2<f64> {
    let g = cocc.t().dot(smat).dot(cocc);
    let (lam, u) = maths::eigh(&g);
    let mut ginv = Array2::<f64>::zeros((lam.len(), lam.len()));
    for i in 0..lam.len() {
        if lam[i].abs() > 1.0e-10 {          // 近线性相关的方向直接丢弃
            ginv[(i, i)] = 1.0 / lam[i].sqrt();
        }
    }
    cocc.dot(&u).dot(&ginv).dot(&u.t())      // C·U·Λ^(-1/2)·Uᵀ
}

/// 由全空间占据轨道构造闭壳层密度矩阵 D = 2CCᵀ
pub fn density_from_coefs(cocc: &Array2<f64>) -> Array2<f64> {
    cocc.dot(&cocc.t()) * 2.0
}
//运行RKS-SCF   整个scf核心东西
#[allow(clippy::too_many_arguments)]//这里允许过多的函数参数
pub fn scf(
    ev: &Evaluator,             //传入Evaluator的只读引用，内部包含tmat, smat, engine等
    vmat: &Array2<f64>,         //核引矩阵
    nelec: usize,               //电子数
    sub: Option<&[usize]>,      //子空间
    guess: Option<&Array2<f64>>,//初猜密度
    max_iter: usize,            //最大迭代次数
    tol: f64,                   //收敛容差
    verbose: bool,              //是否打印日志（想起了pyscf）
) -> ScfResult {
    let nato = ev.smat.nrows();                  //总基函数数从重叠矩阵行数取
    assert!(nelec % 2 == 0, "闭壳层SCF需要偶数电子,当前 {nelec}"); //电子数必须为偶数
    let nocc = nelec / 2;                        //总电子数/2得到轨道占据数    
    let hmat = ev.tmat + vmat;                   //核心哈密顿：动能+势能
    let (eps0, c0) = solve(&hmat, ev.smat, sub); //调用广义本征值函数，传入哈密顿矩阵和重叠矩阵，得到初猜轨道能量和轨道系数
    let mut cmat = c0;                                      
    let mut dmat = match guess {                 
        Some(d) => d.clone(),
        None => density(&cmat, nocc, sub, nato),
    };
    let mut diis = Diis::new(8);                 //创建diis对象8
    let mut ele_eng = f64::INFINITY;             //设置一个无穷大，为了第一轮可以顺利进行
    let mut delta = f64::INFINITY;
    let mut converged = false;
    let mut niter = 0;
    let mut eps = eps0;
    for it in 1..=max_iter {                     
        niter = it;          //记录迭代到第几次了
        let (jmat, kmat) = ev.engine.jk(&dmat);   //传入密度矩阵得到库伦矩阵和交换矩阵
        let g = ev.grid(&dmat);           //传入密度矩阵得到网格数据
        let vxc = ev.xcmat(&g);           //传入网格数据得到交换相关势矩阵
        let fmat = &hmat + &jmat - &kmat * (ev.exact_x * 0.5) + &vxc; //计算Fock矩阵见公式（10）
        let eng = (&dmat * ev.tmat).sum() + (&dmat * vmat).sum() //计算电子总能量公式（2）
            + 0.5 * (&dmat * &jmat).sum()
            - 0.25 * ev.exact_x * (&dmat * &kmat).sum()
            + g.e_xc;
        delta = (eng - ele_eng).abs();     //计算能量差
        if verbose {
            println!("  iter {it:>3}: E_ele = {eng:>18.10}  ΔE = {delta:>9.2e}");
        }
        ele_eng = eng;
        if delta < tol && it > 1 {         //如果能量差小于容差，并且迭代次数大于1，则收敛
            converged = true;
            break;
        }                                     //收敛的话Fock矩阵核密度矩阵应该可以对易，所以这err就是FDS-SDF接近0，也就是快收敛了
        let err = Diis::commutator(&fmat, &dmat, ev.smat); //把当前的 Fock 矩阵和误差，拿去喂给 DIIS 算法，看看它能不能利用历史数据，
        let extrap = diis.extrapolate(&fmat, &err);        //凭空捏造（外推）出一个更好、更完美的 Fock 矩阵
        let fock = extrap.as_ref().unwrap_or(&fmat);       //详细参考该网址https://ajz34.readthedocs.io/zh-cn/latest/QC_Notes/SCF_Series/diis_comprehen.html
        let (e_new, c_new) = solve(fock, ev.smat, sub);    //该网址讲了PySCF的DIIS理论与实现DIIS的过程，用于加速SCF收敛
        eps = e_new;                                       //该网址讲了很多量子化学程序的理论与相关代码
        let d_new = density(&c_new, nocc, sub, nato);
        if extrap.is_some() {
            dmat = d_new;
            cmat = c_new;
        } else {
            dmat = &dmat * 0.5 + &d_new * 0.5;
            cmat = c_new;
        }
    }
    ScfResult {
        cocc: expand_coefs(&cmat, nocc, sub, nato),
        dmat,
        eps,
        ele_eng,
        converged,
        niter,
        delta,
    }
}
//12.7日完成，开始研究xc.rs
//rust不会的代码记录
//.into_par_iter() CPU多线程并行迭代器
//.clamp() 限制在一个范围内
//.iter()   迭代器,借用该数组
//.enumerate() 迭代器，返回索引1，2，3...
//.usize     即一个一维数组切片

//ndarray库的代码
//.insert_axis(Axis(1)) 在第1个维度插入一个维度 0行1列
//.t() 转置矩阵m行n列转置为n行m列
//to_vec() 将ndarray数组转成vec向量
//.nrows 获取矩阵行数

//rswfn库里的代码
//g.vrhop 交换相关能对电子密度的偏导
//g.vsigmap 交换相关能对电子密度梯度平方的偏导
//.engine.jk(dmat) 传入密度矩阵得到库伦矩阵和交换矩阵
//maths的.matrix_nhalf() 对称正交化这个有点复杂：1.对重叠矩阵对角化 2.对特征值开负二次方根 3.对特征向量左乘一个矩阵 得到了X=S^(-1/2)
//maths的.eigh()         本征值方程，来解出其本征值和本征向量