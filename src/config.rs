//12.6开写 这里没有任何算法，仅仅只是个“把人的输入翻译成程序能懂的东西”的配置文件
use std::path::Path;
#[derive(Debug, Clone, )]
pub struct Config {
    pub xyz:String,       //分子几何
    pub fragment:String,   
    pub functional:String,
    pub basis:String,
    pub cp:bool,          //片段是否用整个分子的基函数
    pub radial:usize,     //径向格点数
    pub angular:usize,    //球面格点数
    pub max_iter:usize,   
    pub tol:f64, 
    pub verbose:bool,
}
impl Default for Config {
    fn default() -> Self {
        Self {
            xyz: "system.xyz".into(),
            fragment: "fragment.txt".into(),
            functional: "b3lyp".into(),
            basis: "6-31g(d,p)".into(),
            cp: true,           //弱相互作用默认开 CP（w.CB）；成键体系应关掉
            radial: 75,
            angular: 194,
            max_iter: 80,
            tol: 1.0e-9,
            verbose: false,

        }
    }
}
impl Config {                     // 基组来源：先当文件路径，再当自带基组名，最后交给 rswfn 内置库
    pub fn basis_source(&self) -> BasisSource {
        let raw = self.basis.trim();              // 去掉前后空格
        if Path::new(raw).is_file() {             // 如果是文件路径就直接返回
            return BasisSource::File(raw.to_string()); 
        }
        let key: String = raw.to_ascii_lowercase().replace(' ', "");//转为小写，删去空格
        match key.as_str() {     // 这几个基组随项目打包，编译期就嵌进二进制，运行时不依赖 data 目录
            "6-31+g(d,p)" | "6-31+g**" => {
                BasisSource::Text(include_str!("../data/basis/6-31+g(d,p).g94"))
            }
            "6-311+g(2d,p)" | "6-311+g**" => {
                BasisSource::Text(include_str!("../data/basis/6-311+g(2d,p).g94"))
            }
            "6-311g(d)" | "6-311g*" => BasisSource::Text(include_str!("../data/basis/6-311g(d).g94")),
            "def2-tzvp" => BasisSource::Text(include_str!("../data/basis/def2-tzvp.g94")),
            _ => BasisSource::Name(raw.to_string()),           // 其余交给 rswfn 内置（6-31g(d,p) / def2-svp / sto-3g）
        }
    }
}
// 基组来源
pub enum BasisSource {
    Name(String),          // rswfn 内置基组
    Text(&'static str),    // 编译进来的 Gaussian94 文本
    File(String),          // 外部 Gaussian94 文件,一个路径即可
}
//12.6完成

//刚见到不太认识的代码
// .trim() 去掉前后空格
// .to_ascii_lowercase() 转为小写
// .replace(' ', "") 删去空格
// .is_file() 判断是否是文件
// .into() 类型转换
// .include_str! 宏，把字符串嵌入到二进制文件中
//  &'static      核整个程序共生死的引用