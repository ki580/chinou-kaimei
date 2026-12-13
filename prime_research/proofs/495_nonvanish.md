# 495　二乗を変えずに分子の零を避ける

## 495.1　補題と主項

$\chi$ を法 $N$ の原始指標とする。法 1 を許す。$w$ は $1/2<\sigma=\Re w<1$ の固定点とする。
$$
 \mathcal D(Y)=\{Y<d\le2Y:\ \mu^2(d)=1,\ d\equiv1\bmod 8N\},
 \qquad \xi_d(n)=(d/n).
$$
$\xi_d$ は判別式 $d$ の原始実指標であり、$\chi\xi_d$ は法 $Nd$ で原始。$\#\mathcal D(Y)\sim c_N Y$、$c_N=(8N)^{-1}\prod_{p\nmid 2N}(1-p^{-2})>0$。次の初等的な一次平均で十分である。
$$
 \frac1{\#\mathcal D(Y)}\sum_{d\in\mathcal D(Y)}L(w,\chi\xi_d)
 \ \longrightarrow\
 \frac{1}{1-\chi(2)2^{-w}}
 \prod_{p\nmid 2N}
 \frac{1-\chi(p)^2p^{-2w}/(p+1)}{1-\chi(p)^2p^{-2w}}
 \ne0. \tag{2173}
$$
この形の非消滅は二次捻りの標準的な一次モーメントの範囲である。ここでは $w$ は臨界線上になく、必要な版の証明を残す。$\chi=\bar\psi,\ w=1-\rho/2$ とすれば、機能等式で (2172) が従う。

## 495.2　判別式に関する和

$(n,N)=1$ とし、$n=2^e m$、$m$ 奇数。$m$ が平方数でない場合、$Y\le T\le2Y$ に一様に
$$
 \sum_{d\in\mathcal D(Y),\ d\le T}\xi_d(n)
       \ll_{N,\varepsilon} Y^{1/2}n^{1/4+\varepsilon} \tag{2174}
$$
が成り立つ。$d\equiv1\bmod 8$ なので $\xi_d(2)=1$。奇数部分は $d\mapsto(d/m)$ という非主指標。$\mu^2(d)=\sum_{l^2\mid d}\mu(l)$ として $d=l^2 u$ に変数変換する。$(l,2Nm)=1$ の場合だけでよい。$u$ の条件は法 $8N$ で一つの等差数列、公差が $m$ に対して可逆なので指標和は定数倍の区間和である。Pólya–Vinogradov の不等式で $\ll_\varepsilon n^{1/2+\varepsilon}$。誘導された指標の場合も余分な素因子の包除の約数個を $\varepsilon$ に吸収できる。$l\le Y^{1/2}n^{-1/4}$ までこれを用い、その先は $O(Y/l^2+1)$ で足す。範囲が空なら自明な上限を用いる。

$m$ が平方数なら $\xi_d(n)=1_{(d,m)=1}$。固定した $m$ について平均は $\prod_{p\mid m}p/(p+1)$ に収束する。$\#\mathcal D(Y)$ の漸近式と同様に $\mu^2$ を展開し、$l$ の有限範囲で先に極限を取ってから $\sum_{l>B}1/l^2$ で残りを落とすことができる。

## 495.3　短い二つの和

$\omega=\chi\xi_d,\ Q=Nd,\ \chi(-1)=(-1)^\alpha$ とする。標準の平滑な近似機能等式は
$$
 \begin{split}
 L(w,\omega)
 &=\sum_{n\ge1}\frac{\omega(n)}{n^w}V_w(n\sqrt{\pi/Q})\\
 &\quad+\epsilon(\omega)(Q/\pi)^{1/2-w}
 \frac{\Gamma((1-w+\alpha)/2)}{\Gamma((w+\alpha)/2)}
 \sum_{n\ge1}\frac{\overline\omega(n)}{n^{1-w}}
               V_{1-w}(n\sqrt{\pi/Q}),\\
 V_w(x)&=\frac1{2\pi i}\int_{(2)}
 \frac{\Gamma((w+\alpha+z)/2)}{\Gamma((w+\alpha)/2)}
 e^{z^2}x^{-z}\,\frac{dz}{z}.
 \end{split}\tag{2175}
$$
実際、一つ目の和を積分にまとめ、完成 $L$ 関数の積分路を $-2$ に移して機能等式を使えば得る。$d>1$ で $\omega$ は原始非主指標。Gauss 和の積の公式で $\epsilon(\omega)=\epsilon(\chi)\epsilon(\xi_d)\chi(d)\xi_d(N)=\epsilon(\chi)$。$\epsilon(\xi_d)=1$、$d\equiv1\bmod 8N$ を用いた。

$V_w(x)$ は $x\downarrow0$ で 1 に収束し、$x\ge1$ で任意冪の減衰を持つ。$xV_w'(x)$ も有界で大きいところで任意冪減衰。積分線を動かせばよい。$1-w$ も同じ。従って両方で $n\le Y^{1/2+\delta}$ までに切れて、$d\in[Y,2Y]$ での重みの全変動は一つ目で $O(1)$、二つ目で $O(Y^{1/2-\sigma})$。$\delta>0$ は十分小さい固定数。

(2174) と部分和分により、平方数でない奇数部分からの寄与は、平均を取って
$$
 \ll Y^{-1/2}(Y^{1/2+\delta})^{5/4-\sigma+\varepsilon}
     +Y^{-\sigma}(Y^{1/2+\delta})^{\sigma+1/4+\varepsilon}=o(1).
$$
平方数の奇数部分は $n=2^e l^2,\ l$ 奇数。第二の和の絶対値の平均は
$$
 \ll Y^{1/2-\sigma}
       (Y^{1/2+\delta})^{\sigma-1/2}\sum_{e\ge0}2^{-e/2}=o(1).
$$
第一の和は $\sum_{e,l}(2^e l^2)^{-\sigma}<\infty$ で抑えられ、前節の密度と優収束を用いる。$p\nmid2N$ での局所因子は $1+\frac p{p+1}\sum_{k\ge1}(\chi(p)^2p^{-2w})^k$。これで (2173) を得る。積は絶対収束し各因子が非零である。$\square$
