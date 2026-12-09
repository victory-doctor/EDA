use rswfn::rsxcs::XcFunc;
pub fn resolve(name: &str) -> Result<(XcFunc, f64), String> { //这里输出一个泛函核一个与HF的精确交换值ax
    let func = XcFunc::from_name(name).ok_or_else(|| {
        format!("rswfn 不支持泛函 \"{name}\"(可用:svwn5/blyp/bp86/pbe/pbe0/b3lyp)")
    })?;
    let exact_x = match func.name() {
        "b3lyp" => 0.20,  //这里是HF的精确交换值
        "pbe0" => 0.25,
        _ => 0.0,
    };
    Ok((func, exact_x))
}
//12.7日完成
//format! 把各种变量和文字，拼成一段全新的字符串。
//