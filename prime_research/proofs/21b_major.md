# 21 補　主要弧をまとめて引く

第21章の $\theta,\eta,X,H,Q$ を使う。$L=\log X$、$\eta<10^{-5}$ とし、必要に応じさらに小さくする。$|\psi|\le1$ で導関数は固定次数ごとに $X^{o(1)}$、台は正の固定区間。$a/q$ は既約で $q\le Q$。この補題は $1/4$ 以上の指数を使う別経路でも使えるように $7/29<\theta<1/3$ で示す。$T=X^{1-\theta+3\eta}$。この章の結果を使うときには、前章と共通の $\theta$ を選ぶ。

## 21.8　必要な零点の個数

原始 Dirichlet 指標の非自明零点を重複度つきで数える。導手 1 はゼータ関数とする。
$$
 \sum_{d\le Q}\sum_{\chi\bmod d}^* N(\sigma,T,\chi)
     \ll L^C T^{(5/2)(1-\sigma)},\qquad
 N(\sigma,T,\chi)=\#\{\rho=\beta+i\gamma:\beta\ge\sigma,\ |\gamma|\le T\}.
 \tag{164}
$$
この範囲では古典的な評価で十分である。$\sigma\le1/2$ は単位区間当たり $O(L)$ から出る。$1/2\le\sigma\le0.98$ は法ごとの古典的零点密度評価の小さい方
$$
 \sum_{\chi\bmod d}N(\sigma,T,\chi)
 \ll_\epsilon(dT)^{\min(3/(2-\sigma),\,3/(3\sigma-1))(1-\sigma)+\epsilon}
$$
を使う。例えば [Chen–Gupta–Li の序論 (1.4),(1.5)](https://arxiv.org/html/2507.08296v2) にある Ingham 型と Huxley 型の既存評価である。最小値は $\le12/5$、$1-\sigma\ge0.02$ なので $\epsilon$ を十分小さくし、$Q\le T^{0.00002}$ 通りを足してよい。$\sigma$ の一様性には十分細かい固定格子に丸め下げてもよい。

$\sigma>0.98$ では、誤差の $T^\epsilon$ を許さない形を確認する。$U=T^{0.13},\ Y=T^{0.9}$ として
$$
 M_U(s,\chi)=\sum_{r\le U}\mu(r)\chi(r)r^{-s},\qquad
 c_n=\sum_{r\mid n,\ r\le U}\mu(r).
$$
$e^{-n/Y}$ の Mellin 反転で $L(s,\chi)M_U(s,\chi)$ を使い、$s=\rho$ において $\Re z=2$ から $\Re z=1/2-\beta$ に移す（同じ論文 §12.1 の (12.1)）。$z=0$ の留数は 0。ゼータ関数の極による項は $|\gamma|\le L^2$ のゼータ零点 $O(L^3)$ 個を除き無視できる。新しい直線の積分は $\Gamma(z)$ の減衰、凸性評価、$M_U$ の自明な評価から
$$
 \ll Y^{1/2-\beta}(QT)^{1/4+o(1)}U^{1/2}=o(1).
$$
$n=1$ の項が $1+o(1)$、$1<n\le U$ で $c_n=0$ なので、共通に決めた $O(L)$ 個の二進区間の一つで
$$
  \left|\sum_{n\asymp N}c_n e^{-n/Y}\chi(n)n^{-\rho}\right|\gg1/L,
 \qquad U\le N\le Y L^2 .
$$
末尾は途中で切ってよい。初めて $M=N^j\ge T^{0.575}$ になる正整数 $j$ を取り $j\le5,\ M\le T^{1.15}$。$j$ 乗した和の係数は $d_{2j}(m)$ 以下で $M<m\le2^j M$、二乗和 $\ll M L^C$ である。例えば $d_r^2\le d_{r^2}$ と調和級数から従う。

係数を共通にするため $m^{-\beta}$ から $M^{-\beta}$ を外し、$(m/M)^{-\beta}=\sum_{l\ge0}\beta^l(-\log(m/M))^l/l!$ を使う。$l>\lceil L\rceil$ は全て足しても無視できる。係数は $O(1)$ 倍で済み、$O(L)$ 通りの $l$ の一つについて
$$
 \left|\sum_m b_m\chi(m)m^{-i\gamma}\right|\gg M^\sigma/L^C,
 \qquad \sum_m |b_m|^2\ll M L^C .
$$
区間と $l$ を固定し、同じ指標内では縦座標が 1 以上離れるよう $O(L)$ 色に分ける。その一色の個数を $R$ とする。

$m/M$ に関し、係数の台で 1 の滑らかな固定区間重みのついたベクトル $(\chi(m)m^{-i\gamma})_m$ の Gram 行列を考える。成分は二つの指標の商と高さの差に対する滑らかな和である。Mellin 反転で実部を $1/2$ へ移すと、非主指標部分および極以外の積分は凸性評価から $O(M^{1/2}(Q^2 T)^{1/4+o(1)})$。原始化に伴う Euler 因子も $T^{o(1)}$ 以内。商が主指標になるのは二つの原始指標が一致するときだけで、その場合の極の項は $O(M(1+|\gamma-\gamma'|)^{-2})$。従って行の絶対値和が $\ll M+R M^{1/2}T^{0.26}$。作用素ノルムの上界にすると
$$
 R\ll L^C M^{2(1-\sigma)}(1+R M^{-1/2}T^{0.26}).
$$
$0.575(1/2-0.04)>0.26$ のため右の $R$ の項を吸収できる。$M\le T^{1.15}$ を使い、区間・$l$・色の全てを足して (164) が出る。

## 21.9　正規化と直交性

$$
 \mathcal S(\omega)=X^{-1}\sum_n\psi(n/X)\Lambda(n)e(n\omega),\qquad
 I_s(v)=\int\psi(t)t^{s-1}e(vt)\,dt.
$$
$\omega=a/q+v/X,\ |v|\le 10QX/H$ で第15章 (105)–(107) の符号を反転した形は
$$
 \mathcal S(\omega)=\frac{\mu(q)}{\varphi(q)}I_1(v)
 -\sum_{\chi\bmod q}c_\chi(a)
       \sum_{\rho_{\chi^*},\,|\gamma|\le T}
        X^{\rho-1}I_\rho(v)
 +O(X^{-1+2\eta}).
 \tag{165}
$$
$|c_\chi(a)|\le \sqrt{d_\chi}/\varphi(q)$、$d_\chi$ は導手。第11章 (68) の自明零点項、素数冪の除去と原始化の誤差は $O(QL^2/X)$。$|\gamma|>T$ は $|v|\ll T X^{-2\eta}$ なので $\log t$ で十分な回数の部分積分をすれば、指標の個数と全零点の尾を含め $O(X^{-100})$ にできる。全弧で誤差の二乗を $dv$ で足しても $O(X^{-1})$ 以下である。

以降は $v\in\mathbb R$ での二乗積分を使う。**離散版**では、$\psi$ の台を長さ $B$ の一つの区間に入れ、$v\in B^{-1}\mathbb Z+\tau_{a,q}$ での二乗和を $B$ で割っても同じである。$B$ は固定定数。平行移動 $\tau_{a,q}$ は各分数ごとに自由でよい。

$u=1-\beta,\ u_* = L^{-4/5}$。まず $u\ge u_*$ に属する零点だけの和を $E_{a,q}$ とする。個々の分数で $v$ を全直線または全格子に拡張してから Plancherel または Parseval を適用する。$\psi$ 側に戻ると平行移動に由来する位相は二乗で消える。$c_\chi(a)$ は $a$ の関数として定数倍の指標であるから、全ての既約分子を足すと指標ごとの平方だけが残る。$\varphi(q)|c_\chi(a)|^2\le d_\chi/\varphi(q)$。一指標内では $|\psi|^2$ を滑らかな固定上界で置き換え、二乗を展開すると高さ $\gamma,\gamma'$ の対は
$$
 \ll X^{-u-u'}(1+|\gamma-\gamma'|)^{-2}.
$$
単位高さ当たりの零点数と $2ab\le a^2+b^2$ で総和は $\ll L\sum_\rho X^{-2u}$。一原始指標は法 $q=d m$ ごとに一度ずつで、$\sum_{m\le Q/d}d/\varphi(dm)\ll L^C$。これで
$$
 \sum_{q\le Q}\sum_{a(q)}^*\|E_{a,q}\|_2^2
  \ll L^C\!\!\sum_{d\le Q,\chi^*,\rho:\,|\gamma|\le T,\ u\ge u_*}
        X^{-2u}
  \ll \exp(-c L^{1/5}).
 \tag{166}
$$
最後は (164) と $(5/2)(1-\theta+3\eta)<2$ を使う。例えば $u$ を $1/L$ 刻みで分類すれば十分である。

## 21.10　残りの零点の導手に注目する

$0<u<u_*$ の個数は (164) から $\exp(O(L^{1/5}))$ 以下。実原始指標の実零点という例外を除き、Iwaniec, *On zeros of Dirichlet's L series*, Invent. Math. 23 (1974), Theorem 2 の零点のない領域
$$
 u\gg\frac{1}{\log(2\,\operatorname{rad}d)+(\ell'\log(2\ell'))^{3/4}},
 \qquad \ell'=\log(3d(3+|\gamma|))
 \tag{167}
$$
を使う。$\operatorname{rad}d=\prod_{p\mid d}p$。定数と形は [Banks–Shparlinski, Remark 7.3](https://arxiv.org/html/1801.10276v1) も参照。ゼータ関数には古典的な Vinogradov–Korobov 領域でよい。従って導手の奇数部分 $d_0$ が $\ge\exp(c L^{4/5})$。例外についても、$d>\exp(L^{7/10})$ なら実原始指標の導手の 2 冪部分は高々 8 なので $d_0\gg\exp(L^{7/10})$。残る $d\le\exp(L^{7/10})$ の実例外は Landau–Page により高々一個。ここまでで (165) のうち (166) に入らない項を分類した。

**一つの弧での結論。** $\|I_\rho\|_2\ll1$。各零点の係数は $\ll d^{-1/2}\log(2d)$ 以下（$\varphi(q)\ge\varphi(d)$）。従って大導手の全項を一つの分数で足しても無視できる。最後の実例外にも任意の $A$ に対して $O_A(L^{-A})$ が使える。実際 $d>L^{4A+8}$ なら係数が小さく、それ以下では Siegel の定理 $u\gg_\epsilon d^{-\epsilon}$ で十分。よって任意の一つの既約分数について
$$
 \left\|\mathcal S(a/q+v/X)-\frac{\mu(q)}{\varphi(q)}I_1(v)
       \right\|_{2,\ |v|\le 10QX/H}\ll_A L^{-A}.
 \tag{168}
$$
定数は Siegel の定理のため非有効。第10章で使った 2026 年の実零点排除を仮定すれば、ここも $\exp(-cL^{1/5})$ とできるが、以下の結果にその仮定は不要である。

**多数の弧での結論。** $q=2^h q_0$（$q_0$ 奇数）で、選んだ分子の個数 $A(q)$ が (148) を満たすとする。第15章 (108) により一つの原始零点の寄与は全体の二乗ノルムの平方根で $\ll d_0^{-1/4} X^{-u}$。従って大導手の零点は全部足しても (166) と同じ形で抑えられる。実例外が残るときは $d_0\ge\exp(c_0/(2\delta))$ ならこの上界を使い、$1<d_0<\exp(c_0/(2\delta))$ なら (148) によって $m=q/d\ge\exp(c_0/(2\delta))$ なので (108) の収束級数の尾を使う。$d_0=1$ の実指標は有限個で、この範囲に零点がない。主項のうち $q>2$ も (148) と $\mu(q)=0$ for $4\mid q$ から同様に級数の尾で抑えられる。ゆえに
$$
 \sum_{q\le Q}\sum_{a\ {\rm selected}}
  \left\|\mathcal S(a/q+v/X)
  -1_{q\le2}\frac{\mu(q)}{\varphi(q)}I_1(v)\right\|^2_{2,\ |v|\le 10QX/H}
    \ll e^{-c L^{1/5}}+e^{-c/\delta}.
 \tag{169}
$$
この最後の結論には Siegel の下界も使わない。単に (168) に分数の個数を掛ける方法だと、この範囲には届かない。
