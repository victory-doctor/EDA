//这里是sobEDA和sobEDAw的核心计算逻辑
//参考网址：http://sobereva.com/685 参考文章：https://doi.org/10.1021/acs.jpca.3c04374
//不熟悉的代码也会注释，注释可能会较多
//先根据图16讲讲如何描述这四个态，用密度矩阵D来描述
//1. 片段，就是独立的SCF收敛即可
//2. 前分子态，直接用片段的密度矩阵加和即可
//3. 冻结态，难点在此，G=前分子轨道系数*前分子密度矩阵*前分子轨道系数来描述重叠程度
//Cf=G^-1/2*Cp 严格正交化得到这个Cf，
//4. 最终态，就是整体的SCF收敛即可
use rswfn::base::HARTREE2KCAL;
//4. 最终态，就是整体的SCF收敛即可
use ndarray::Array2;
use rswfn::base::{Atoms, Basis, Mole};
use rswfn::qmcal::ks::RKS;
use rswfn::rsbse;
use rswfn::rsint::{Engine, RsInt};
//这里先定义一个分子片段
#[derive(Clone, Debug)]
pub struct Fragment {
    pub charge: i32,        //片段电荷
    pub spin: i32,          //片段自旋多重度
    pub atoms: Vec<usize>,  //片段原子编号
}
//这里是单个分子片段的能量计算结果
#[derive(Clone, Debug)]
pub struct FragmentEnergy {
    pub ele: f64,           //电子能量
    pub nn: f64,            //核-核排斥能
    pub total: f64,         //总能量
    pub natm: usize,        //片段原子数
    pub inter:usize,        //SCF迭代次数
}
// 这里是sobEDA计算结果的定义
#[derive(Clone, Debug, Default)]//Default默认值0
pub struct EdaResult {
    pub e_els: f64,         //静电能        由核-核排斥+电子-电子排斥+电子-核吸引能组成
    pub e_x: f64,           //交换能        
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
    let lines: Vec<&str> = text
        .lines()
        .map(|l| l.split('#').next().unwrap_or("").trim())
        .filter(|l| !l.is_empty())
        .collect();
    if lines.is_empty() {
        return Err("fragment.txt 为空".into());
    }
    let n: usize = line


//不认识的rust代码
//.filter 是过滤掉空行，空的扔了
