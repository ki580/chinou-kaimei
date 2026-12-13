# 79　初めて短い関係が生じる素数

第75章の約数和の上界を $N$ の固定冪を越えてそのまま使うと、誤差が大きくなり過ぎる。そこで、法を組み立てる途中で初めて観測と近い分数が現れたところで止める。止まった法に素数をさらに掛けた数の約数和は不要となる。

## 79.1　記号

第78章の条件と記号を使う。$C\ge10$ は後に固定する定数、$Z=U^{16}$ と置く。
$$
 \begin{split}
 h&=\lfloor Z^C\rfloor,\qquad R_s=Z,\qquad R_b=10hZ,\\
 \mathcal M_0&=\{p\text{ 素数}: Z^{3C}<p\le e^{m_*}\},\qquad Z\le m_*<2Z,\\
 \mathcal G_\lambda(q)&=\sum_{a\bmod q} K_\lambda(az/q),
 \qquad \mathcal G_\lambda^\circ(q)=\mathcal G_\lambda(q)-1 .
 \end{split}
 \tag{617}
$$
$C$ の後で $\gamma$ を小さく、例えば $16\gamma(4C+10)<1/2$ となるようにする。$\lambda_0/2\le\lambda\le\lambda_0$ とする。$q$ は奇数の正整数。

$q$ を「良」と呼ぶ条件を
$$
 0\ne a\bmod q\quad\Longrightarrow\quad \rho(az/q)>R_b
 \tag{618}
$$
とする。1 は良、良の約数は良である。それ以外を「不良」とする。$\log q\le C'Z\log Z$ の範囲では、良のとき $\mathcal G_\lambda^\circ(q)\le e^{-c Z^2}$ である。ここで $C'$ は任意の固定値でよく、(614) を使った。$p\nmid r$ について
$$
 B_p(R;r)=\{b\bmod p:\exists a\bmod r,\quad \rho((b/p+a/r)z)\le R\}.
$$

## 79.2　大きくした集合の重み

$\log r\le C'Z\log Z$、$R\le hR_b$ なら
$$
 \sum_{\substack{p\in\mathcal M_0\\p\nmid r}}
       \frac{|B_p(R;r)|}{p}\ \ll Z^2.
 \tag{619}
$$

**証明。** (595) と同じ条件つきの窓を使い、長さ $\lceil Z^2\rceil$ からその二倍までの互いに重ならない窓で、残る桁の密度が $\ge\delta/4$ のものを $t\gg_\delta N/Z^2$ 個採る。$I$ を一窓中の自由桁の集合とする。$H_I(r)=H_I+\langle z_I/r\rangle$、第75章の整数 $D_I$ に対する条件を $E_I$ かつ $D_I\equiv0\bmod r$ とする。その確率は $\ge P_\lambda(H)/r\ge\exp(-O(U\log U)-\log r)$。$D_I=0$ の無条件確率は $\le e^{-c_\delta Z^2}$、条件下の $\log(1+|D_I|)$ の平均は $O(Z^2)$。前者は第64章の偶奇、後者は $|D_I|\le 2^{2\lceil Z^2\rceil}\sum_j(P_j^++P_j^-)$ と条件下の Jensen で得られる。

各 $D_I\ne0$ は高々 $\log |D_I|/\log 2$ 個の異なる素数で割れる。0 の場合は $e^{2Z}$ を掛けても小さい。従って
$$
 \sum_{\substack{p\in\mathcal M_0\\p\nmid r}}\frac1p
   \sum_{b\bmod p}K_{H_I(r),\lambda}(bz_I/p)\ll Z^2.
$$
$b\in B_p(R;r)$ なら、全体で距離 $\le R$ を実現した元を各窓に射影する。(586) と (592) の方法により対応する $K$ の窓平均は $\ge 1-2\pi^2\lambda R^2/t\ge9/10$。$(hR_b)^2 Z^2=o(N)$ を使った。これで (619) が従う。$\square$

## 79.3　最初の不良な積

$\mathcal E=\{p\in\mathcal M_0: |B_p(R_b;1)|=p\}$ とし、$\mathcal M=\mathcal M_0\setminus\mathcal E$ と置く。(619) によって $\#\mathcal E=O(Z^2)$ である。この集合は $r$ に依存しない。$m_*$ によらず $e^{2Z}$ まで全部を使って選んでもよい。

**補題79.** $\log r\le C'Z\log Z$ で $r$ が良なら
$$
 \sum_{\substack{p\in\mathcal M,\ p\nmid r\\pr\text{ 不良}}}
       \frac{\mathcal G_\lambda(pr)}p
 \ll Z^2/h .
 \tag{620}
$$

**証明。** まず $pr$ が不良なら $B_p(R_b;r)$ は非零の $b$ を持つ。$b=0$ なら $r$ が良であることに反する。$b,2b,\dots,hb$ は相異なり、皆 $B_p(hR_b;r)$ に属する。 (619) により、不良を作る $p$ の逆数和は $\ll Z^2/h$。

次に $B=B_p(R_s;r)$ とする。$hB$ が $\mathbb Z/p\mathbb Z$ 全体を覆えば、各 $b$ に対して
$$
 \rho((b/p+f(b)/r)z)\le hR_s
$$
を満たす $f(b)\bmod r$ が存在する。これは $2hR_s<R_b$ と $r$ が良であることから一意。さらに $3hR_s<R_b$ と三角不等式で $f(b+b')=f(b)+f(b')$。$p\nmid r$ なので全て 0 である。よって $p\in\mathcal E$ となり矛盾。従って Cauchy–Davenport から
$$
 h(|B|-1)+1\le |hB|\le |B_p(hR_s;r)|.
$$
もう一度 (619) を使うと
$$
 \sum_{p\in\mathcal M,\ p\nmid r}
    \frac{|B_p(R_s;r)|-1}{p}\ll Z^2/h .
 \tag{621}
$$
$pr$ 上で $\rho\le R_s$ を実現する分子は同じ $b$ に対し高々一つである。これも $r$ が良であるため。従って (614) と (586) より
$$
 \mathcal G_\lambda(pr)\le |B_p(R_s;r)|+O(pr\,e^{-c Z^2}).
$$
最後の誤差は総和でも無視できる。最初の逆数和と (621) を合わせれば (620) となる。$\square$

この補題では $\rho$ の大小を二つの半径で調べた。大きな半径で不良が生じる確率を抑え、小さな半径でそのときの Fourier 係数の総量を抑えた。$pr$ 自身が不良であっても、その次の $p'$ で同じ推論ができるとは仮定していない。
