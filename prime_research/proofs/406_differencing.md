# 406　まれな差でも法を一つずつ外せる

第405章で $E_\ell$ または $E_{\ell,\ell'}\le X^{-100\sigma}$ の組を良い組と呼ぶ。良い組で $W(m)$ は $G$、$w_\psi$、1 のいずれかの一個または二個の積とする。ここでは $W\ge0$ が必要で、差 $G-w_\psi$ は先に展開する。区間 $I\subset[U,2U]$ を任意に固定する。

## 406.1　仮定と結論

$D\mid M$ の素因数を互いに素な組 $Q,D_1,\ldots,D_r$ に分ける。$Q,D_j\le X^{2\sigma}$、$r\le r_0=\lceil 3/\sigma\rceil$。$p\mid D$ に対し実関数 $F_p$ を $\mathbb F_p$ に持ち、$\prod_{p\mid D}\max(1,\|F_p\|_\infty)\le X^{o(1)}$ とする。$F_S(m)=\prod_{p\mid S}F_p(m)$ と書く。$Q$ の各素因数では $j\le2^{r_0}$ 個の相異なるシフトについて
$$
 \left|\frac1p\sum_{m\bmod p}\prod_{i=1}^{j}F_p(m+w_i)\right|
         \le C_p p^{-1/3},\qquad
 C_p\ge\max(1,\|F_p\|_\infty)^{2^{r_0}},\quad
             \prod_{p\mid Q}C_p\le X^{o(1)} . \tag{1879}
$$
$Q\ge X^\sigma$ とする。このとき、ある $\omega>0$ が $d,\delta$ だけで決まり、
$$
        \left|\frac1U\sum_{m\in I}W(m)F_D(m)\right|\ll X^{-\omega}.
 \tag{1880}
$$

## 406.2　差の選択

各段階 $j$ で $|s|\le hU,\ D_j\mid s$ の上に重み $J_\ell(s)$、二変数のときは $J_\ell(s)J_{\ell'}(s)$ を置いて正規化した確率 $\mu_j$ を使う。重みの零周波数の積は 1 である。(1875) を法 $D_j$ と $D_j Q$ に適用すると、全重みは $(2\lfloor hU\rfloor+1)/D_j+O(U X^{-100\sigma})$ で正、かつ
$$
        \mu_j(s\equiv u\bmod Q)=
                Q^{-1}(1+O(X^{-90\sigma})) \tag{1881}
$$
と全ての $u$ について成り立つ。$D_j,Q$ は互いに素である。

$W_I=1_I W$ と置く。その総和は $O_d(U)$。この確率に入る任意の $s$ について
$$
       U^{-1}\sum_{m\in\mathbb Z}|W_I(m+s)-W_I(m)|\ll_d h^{1/2}.
 \tag{1882}
$$
重み自体のずれは (1874) を使い、積の差を展開して $G^+$ または定数の積で抑える。それらの総和が $O_d(U)$ であることは (1875) の法 1 から出る。区間の端では長さ $O(hU+1)$ の区間に同じ上界を使い、総和 $O_d(hU+1+U X^{-100\sigma})$ である。

## 406.3　反復

残りの積が $H(m)K(m)$ で、$H$ は周期 $D_j$、両者の最大値は $X^{o(1)}$ とする。前段までに平行移動した何個かの積でもよい。(1882) と $H(m+s)=H(m)$ より、規格化した和は
$$
 U^{-1}\sum_m W_I(m)H(m)\mathbb E_{s\sim\mu_j}K(m+s)
                  +O(X^{-\sigma/2+o(1)}).
$$
非負の $W_I$ を測度に使って Cauchy を取る。絶対値の二乗は
$$
 \le X^{o(1)}\mathbb E_{s,t\sim\mu_j}
       \left|U^{-1}\sum_m W_I(m)K(m+s)K(m+t)\right|
         +O(X^{-\sigma/2+o(1)}). \tag{1883}
$$
$s,t$ は独立。先の差を固定し、まだ処理していない $D_j$ に属する因子を全て $H$ にして順に使う。Jensen の不等式も使うと、元の絶対値の $2^r$ 乗は、$X^{o(1)}$ 倍の次の量に $O(X^{-\sigma/2+o(1)})$ を加えたもので抑えられる。
$$
 \mathbb E_{\{s_j,t_j\}}
 \left| U^{-1}\sum_m W_I(m)
       \prod_{w\in\mathcal W} F_Q(m+w)\right|,\quad
 \mathcal W=\left\{\sum_{j\le r}u_j:u_j\in\{s_j,t_j\}\right\}.
$$
$\mathcal W$ は重複を含めて $2^r$ 個。$r=0$ なら一つの 0 だけである。

(1875) を法 $Q$ に用いると、各組の内側は $O_d(1)$ 倍の法 $Q$ の一様平均の絶対値と $O(Q X^{-100\sigma+o(1)})$ で抑えられる。ここで (1881) により全ての差の法 $Q$ の分布を独立一様に替え、上界に $1+o(1)$ を掛ければよい。CRT で各法ごとに分かれる。$p\mid Q$ ごとに二つの異なる選び方の和が一致する確率は $1/p$ だから、衝突の確率は $O_r(1/p)$。衝突がなければ (1879)、あれば単純な最大値を使う。従って期待値は
$$
 \ll_d \prod_{p\mid Q} C_p(p^{-1/3}+O_r(1/p))
                +O(X^{-90\sigma+o(1)})\le X^{-\sigma/3+o(1)} .
$$
$\omega(M)=O(L/v)$ であるので固定定数の素因数個の積も $X^{o(1)}$ に入る。例えば (1880) の指数に $\sigma/(10\cdot 2^{r_0})$ を使える。$\square$

指数は非常に小さい。この議論では実効的な数値の改善を期待できない。大切なのは、重みの最大値 $K^2$ を支払わずに各段で周期を一つ取り除いたことである。
