use rswfn::rsxcs::XcFunc;
pub fn resolve(name: &str) -> Result<(XcFunc, f64), String> { //这里输出一个泛函核一个与HF的精确交换值ax
    let func = XcFunc::from_name(name).ok_or_else(|| {
        format!(
            "不支持泛函 \"{name}\"。\n  内置: svwn5(lda) / blyp / bp86 / pbe / pbe0(pbe1pbe,pbeh) / b3lyp\n  \
             libxc 短名(rsxcs 支持的全部): gga_x_pw91、gga_x_b88、gga_c_p86、\
             mgga_x_tpss、hyb_gga_xc_b3lyp、hyb_gga_xc_pbeh 等"
        )
    })?;
    // 精确交换系数直接问 rswfn,不要再按名字字符串硬编码:
    // 这样 libxc 别名(如 hyb_gga_xc_b3lyp)也能拿到正确的 a_x,
    // 不会掉进 "_ => 0.0" 把 20% 的 HF 交换整块丢掉。见 rswfn XcFunc::exact_x()
    let exact_x = func.exact_x();
    Ok((func, exact_x))
}
//12.7日完成
//format! 把各种变量和文字，拼成一段全新的字符串。
//
