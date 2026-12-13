# 225　法とともに動く短区間での積の一致

窓の中に任意の線形フィルターを置く場合、各ずれを勝手に選べるとして評価する必要はない。ずれの係数は自己相関だから、一つの加法指標を掛けた滑らかな窓の重ね合わせでよい。この加法指標のために第219.4節で指標和を短くした後の中心が法に比例して動く。ここではその場合の補題を示す。

## 225.1　約数で数える

$2\le T\le X,\ 1\le J\le T$、$m$ は固定正整数、$\beta$ は任意の実数とする。$T\le t<2T$ ごとに $|n_i-\beta t|,|n_i'-\beta t|\le J$ を満たす整数 $2m$ 個で、全て法 $t$ の単元、かつ
$$
 n_1\cdots n_m\equiv n_1'\cdots n_m'\pmod t
$$
を満たすものの個数を $E_m(t)$ とする。このとき
$$
 \sum_{T\le t<2T} E_m(t)
 \ll X^{o(1)}
       \left(TJ^m+\sqrt{T/J}\,J^{2m}\right). \tag{1274}
$$

**証明.** $\beta$ は整数だけ動かせる。$0\le\beta<1$ とし、Dirichlet の近似により
$$
 1\le q\le\sqrt{T/J},\quad (a,q)=1,\quad |q\beta-a|\le2\sqrt{J/T}.
$$
各解に $|n_0-\beta t|\le J$ となる整数 $n_0$ を全通り付ける。少なくとも $J$ 通りある。$b=q n_0-at,\ u_i=n_i-n_0,\ u_i'=n_i'-n_0$ とすると
$$
 |b|\le 5\sqrt{TJ},\qquad |u_i|, |u_i'|\le2J,\qquad
 t\mid D=\prod_i(b+q u_i)-\prod_i(b+q u_i').
$$
$D\ne0$ なら $b,u_i,u_i'$ を固定したとき $|D|\ll_m X^m$、従って $t$ は $X^{o(1)}$ 通り以下、$n_0$ が決まる。最後に $J$ で割ると第二項となる。

$D=0$ なら $t,n_0$ と片側 $m$ 個を先に固定する。どの因子も 0 にはならない。実際 $q n_i=at$ なら $q\mid t$、$t/q>1$ が $n_i$ を割ってしまう。従って反対側は符号も含めて整数の積の分解数の上界 $X^{o(1)}$ で足りる。$J$ で割ると第一項を得る。$\square$

Bourgain–Garaev–Konyagin–Shparlinski [arXiv:1210.6429v1](https://arxiv.org/abs/1210.6429v1) 定理31にも同じ二つの指数がある。同論文はほとんど全ての**素数**の法で全平行移動を同時に扱う。ここでは中心に同じ傾き $\beta$ を課し、合成数を含む法の総和を例外なしで上から抑えた。任意の法ごとに勝手に $\beta$ を決める主張にはならない。

## 225.2　加法位相付き指標和の高次平均

$w$ は $[-2,2]$ に台を持つ固定滑らかな関数、$e(x)=\exp(2\pi i x)$ とし、法 $t>1$ の原始指標の上で
$$
 C(\chi)=\sum_{j\in\mathbb Z} w(j/K)e(\beta j)\overline{\chi(j)},
 \qquad
 \|V\|_p=\left(T^{-2}\sum_{t\asymp T}\sum_{\chi\bmod t}^*
      |V(\chi)|^p\right)^{1/p}
$$
とする。$t\asymp T$ は上と同じ区間である。$1/2\le K\le T,\ 2\le T\le X$ に対し
$$
 \|C\|_{2m}
 \ll X^{o(1)}
 \left(\sqrt K+T^{(m-1)/(2m)}K^{1/(4m)}\right). \tag{1275}
$$
実際、任意の十分小さい $\eta>0$ を取り、$K\le X^{2\eta}$ は自明な上界で $X^{O(\eta)}$ の損失に収まる。あとは Poisson 公式により絶対値の中身を
$$
 \frac K{\sqrt t}\sum_n\chi(n)\widehat w\left((n-\beta t)K/t\right)
$$
としてよい。$|n-\beta t|\le J=X^\eta T/K$ に切ってよく、誤差は任意の冪節約になる。各 $t$ ごとに全指標へ広げて $2m$ 乗を開き、直交性を使う。係数の絶対値は有界なので
$$
 \|C\|_{2m}^{2m}
 \ll X^{-10}+\frac{(K^2/T)^m}{T}\sum E_m(t)
 \ll X^{O_m(\eta)+o(1)}(K^m+T^{m-1}\sqrt K).
$$
$\eta$ を任意に小さくして (1275) を得る。ここでの $X^{o(1)}$ は任意の固定された小冪を許す意味である。$K>T$ も含めた個別の評価
$$
 |C(\chi)|\ll \sqrt T+K/\sqrt T \tag{1276}
$$
は同じ Poisson 公式から直ちに従う。法 $t$ と傾きに対して全て一様である。
