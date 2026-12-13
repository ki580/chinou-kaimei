# 508　余り別の幅の誤差なら相殺を取り除ける

## 508.1　先に特異級数で述べる

$\theta$ は第494章の $\mathcal C$ の一つ。$\Theta_\theta$ はその $L$ 関数の非自明零点の実部の上限とする。原始非主偶指標 $\psi\bmod q$ で $5\mid q$、$\psi^2$ が $\theta$ から誘導されるものを動かす。法 1 の $\theta$ には二次指標だけを使う。関数
$$
 B_\psi(y)=2\sum_{n\le y}(y-n)S^{(q)}(n)\psi(n),\qquad
 U_\psi^{(r)}(Y)=\left(\frac1Y\sum_{Y<h\le2Y}|B_\psi(h)|^r\right)^{1/r}
 \tag{2215}
$$
を考える。主項を引かない。

**定理案508（無条件）。** $r=1,2$ とも
$$
 \boxed{\displaystyle
 \sup_\psi\limsup_{Y\to\infty}
       \frac{\log U_\psi^{(r)}(Y)}{\log Y}
             =\frac{\Theta_\theta}2 .} \tag{2216}
$$
一つの $\psi$ が上限を達成する必要はない。各法を固定して極限を取り、最後に法を動かす。

## 508.2　上限に必要な平均

第507章と同様に、微分は $O_q(\log(2y))$。実際、第507.2節で各 $d$ に対する整数の和は $\psi$ を一周期ごとに足して零となり $O(q)$ である。$\Re z>1$ で
$$
 \int_1^\infty B_\psi(y)y^{-z-2}dy=\frac{2F_{q,\psi}(z)}{z(z+1)} .
 \tag{2217}
$$
$L(0,\psi)=0$ により 0 は正則。分母 $L(2z+2,\psi^2)$ は $\Re z>\Theta_\theta/2-1$ で零を持たず、余分な有限個の因子もここでは非零。実指標の例外零点も $\Theta_\theta$ に含める。

$\sigma=\Theta_\theta/2-1+\delta$、$\delta>0$ は十分小さく $\sigma<-1/2$。第507章の三円定理によって逆数は $O_{q,\eta,\delta}(T^\eta)$。しかし $L(1+z,\psi)$ の零点については仮定できない。$T\le |t|\le2T,\ z=\sigma+it$ では、二つの機能等式から
$$
 |L(z,\psi)L(1+z,\psi)|
        \ll_q T^{-2\sigma}|L(-\sigma-it,\bar\psi)|.
$$
$1-\sigma>1$ を使った。$\alpha=-\sigma>1/2$ なので
$$
 \int_{T\le |t|\le 2T}|L(\alpha-it,\bar\psi)|^2dt\ll_{q,\alpha}T .
 \tag{2218}
$$
これは固定法での標準的な平均である。例えば Hurwitz ゼータへの分割後に Euler–Maclaurin を $N\asymp_q T$ で使う。以下に打切りの詳細を述べる。

$N$ は $q$ の倍数で $N\ge 2q(2T+2)$ を満たす最小のものとする。各剰余類の尾で積分主項は共通下端 $N$ を使うと $O_q(N^{1-\alpha}/(1+|t|))$、端のずれと端点項は $O_q(N^{-\alpha})$。周期 Bernoulli 関数を Fourier 展開した残りは $s=\alpha-it$ として定数倍を除き
$$
 s\sum_{n\ne0}\frac{c_n}n\int_N^\infty u^{-\alpha-1}e^{it\log u+2\pi i n u/q}\,du ,
 \qquad |c_n|\ll_q1 .
$$
$|t/u+2\pi n/q|\gg |n|/q$ なので部分積分一回で積分は $O_q(N^{-\alpha-1}/|n|)$。平滑な Fourier 打切りから極限を取れる。従って $L$ を長さ $N$ の和と $O_q(T^{-\alpha})$ で表せる。Dirichlet 多項式の二乗平均 $(T+O(N))\sum_{n\le N}|a_n|^2$ に $a_n=\bar\psi(n)n^{-\alpha}$ を使えば (2218) を得る。

以上より (2217) の右辺の絶対値二乗を上の高さ範囲で積分したものは
$$
 \ll_{q,\delta,\eta} T^{1-4-4\sigma+2\eta}
 = T^{1-2\Theta_\theta-4\delta+2\eta}.
$$
$\Theta_\theta\ge1/2$ だから二倍区間で総和できる。第507章の Plancherel を用いて (2216) の上限を得る。

## 508.3　下限

実部 $\beta\ge1/2$ の零点 $\rho$ を任意に一つ取る。第496.3節と第495章の捻りで、$L(\rho/2,\psi)\ne0$ となる原始非主偶指標を、二乗の誘導元を変えず $5\mid q$ のまま選べる。$z_0=\rho/2-1$ では $L(z_0,\psi)$ も非零。実の $\rho$ であっても $-3/4\le z_0<-1/2$ は自明零点でない。(2158) の積も法に 5 を含めれば消えない。よって (2217) は $z_0$ に極を持つ。一乗平均の上限指数が $\beta/2$ 未満なら積分はそこで正則となり矛盾。実部の上限を取って (2216) を得る。$\square$

ここで二乗平均を取ることには、個々の幅では十分に抑えにくい振動を残しつつも、**分子の $L$ 関数に別の一般リーマン予想を置かず**分母の一つの指標だけを調べられるという利点がある。
