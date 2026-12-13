# 453　総数が同じであることを保ったまま二つの箱を比べる

$n,s_a$ は (2045),(2046) の良い範囲にあるとする。$z\in[0,1]$ 固定、$h_z(j)=(1-z)^j$。この章では $a$ は添字に使わず、$a=m/n$ とし、列添字は $b$ とする。$n=L^{2+o(1)},\ a=L^{-1+o(1)},\ Q\asymp L$。
$\xi=m/Q,\ \delta=e^{-\xi},\ \lambda=Q\delta$ と置く。記号 $B_{q,z}$ は (2029) の $h_z$ に対応する平均とする。

**補題453。** $n$ 点のうち無作為に $m$ 点を選ぶときの空列数を $N$ として
$$
 \mathbb E h_z(N)-B_{q,z}(m)=
 \frac{m^2}{2n}\left(1-\frac\chi n\right)
    [B_{q,z}(m+1)-B_{q,z}(m)]+O(L^{-1.1}).
 \tag{2048}
$$
右辺の定数は $z$ によらない。$\chi$ を固定した式であり、篩の平均はまだ取っていない。

## 453.1　個数を条件とした積

非復元の場合は各点を独立に確率 $a$ で選び、総数を $m$ に条件付ければよい。復元の場合は各列に平均 $\xi$ の独立な Poisson 個の点を与え、同じ条件を付ける。複素変数 $s$ で
$$
\begin{split}
 A(s)&=1+a(e^s-1),\qquad w(s)=\log(1-a)-\log A(s),\\
 K(s)&= A(s)^n e^{-ms},\quad
 K_0(s)=\exp(m(e^s-1-s)),\\
 F(s)&=\prod_b(1-z e^{s_b w(s)}),\\
 F_0(s)&=(1-z e^{-\xi e^s})^Q.
\end{split} \tag{2049}
$$
$\langle F\rangle_K=\int_{-\pi}^\pi K(it)F(it)dt/\int_{-\pi}^\pi K(it)dt$ と書く。左辺の二項はそれぞれ $\langle F\rangle_K,\ \langle F_0\rangle_{K_0}$。列が空のときだけ重み $1-z$ を掛ける係数抽出である。分母は総数が $m$ になる確率の $2\pi$ 倍、Stirling の式から $\asymp m^{-1/2}$。

両方とも $|t|\le v/\sqrt m$ の外は任意の固定負冪まで無視できる。以下はその確認である。

* $|s|\le 2v^{-2}$ なら $s_b w(s)=-\xi e^s+O(L^{-.43})$、虚部は $o(1)$。各因子の絶対値が 1 以下で、さらに積は $\ll e^{-c_0 z\lambda}$ である。$|K(it)|,|K_0(it)|\le e^{-c_0 mt^2}$。$c_0$ は適宜小さくする。
* $v^{-2}\le |t|\le 1/10$ では両積の各指数の実部が $\le-.45v$ なので積の上界 $\exp(O(L^{.55}))$ は核の減衰で消える。
* $1/10\le |t|\le\pi$ なら $K F$ の絶対値は $\prod_b(|A|^{s_b}+(1-a)^{s_b})\le 2^Q e^{-c_0 m}$。$K_0 F_0$ でも各列の二項は $e^{-\xi(1-\cos t)}, e^{-\xi}$ で足りる。

## 453.2　条件付けで動く分は共通

$|s|\le 2v^{-2}$ で $u_b=s_bw(s)+\xi e^s$ と置く。$\sum_b\Delta_b=0$ から
$$
 \max_b |u_b|\ll L^{-.43},\quad
 \left|Q^{-1}\sum_b u_b\right|\le L^{-1+o(1)}.
$$
$\log(1-z e^{-\xi e^s+u_b})$ を $u_b$ について展開すれば一次の平均と二次の絶対値から
$$
 |\log F-\log F_0|\ll z\lambda L^{-.86},\qquad
 \sup_{|s|\le 2v^{-2}}|F-F_0|\ll L^{-.86}.
$$
対数は各因子の 1 の近くでの枝を足したもの。$\lambda=O(\sqrt L)$ と指数減衰を用いた。Cauchy 評価により中央部で
$$
 (F-F_0)(it)=(F-F_0)(0)+O(v^2|t| L^{-.86}),\qquad
 F_0(it)=F_0(0)+O(v^2|t|).
$$
中央部で $K/K_0=1+O(na^2t^2)=1+O(av^2)$。分母も同じ相対精度である。従って二核の正規化後の差で $F_0$ を積分すると、定数 $F_0(0)$ は打ち消し合い、残りの誤差は $O(av^5/\sqrt m)$。結局
$$
 \langle F\rangle_K-\langle F_0\rangle_{K_0}
       = F(0)-F_0(0)+O(L^{-1.25}).
 \tag{2050}
$$
個別の積の条件付けの誤差を一次の精度で捨てたのではなく、共通の寄与を消した。

## 453.3　零点での差

$\overline u$ を列平均とする。$s=0$ で
$$
 \overline u=-\frac{m^2}{2nQ}+O(L^{-2+o(1)}),\qquad
 \overline{u^2}=\frac{a^2\chi}Q+O(L^{-1.8}).
$$
$\overline{e^u-1}$ の三次剰余は $O(L^{-1.29})$。積の対数では、$e^{u_b}-1$ を二乗以上使う誤差は
$O((z\lambda)^2 L^{-1-.86})$。従って
$$
 F(0)-F_0(0)=(1-z\delta)^Q
 \frac{z\lambda}{1-z\delta}\frac{m^2}{2nQ}
       \left(1-\frac{\chi}{n}\right)+O(L^{-1.25}).
 \tag{2051}
$$
指数を戻すときの二次誤差も $O(e^{-c_0 z\lambda}(z\lambda)^2 L^{-1.72})$ で十分。

最後に独立箱へ球を一つ足す。空箱数が $j$ なら平均の増加は $j z(1-z)^{j-1}/Q$（$j=0$ では零）。従って
$$
 Q[B_{q,z}(m+1)-B_{q,z}(m)]
 =\langle -z\,\partial_z F_0\rangle_{K_0}
 =(1-z\delta)^Q\frac{z\lambda}{1-z\delta}+O(L^{-.45}).
 \tag{2052}
$$
最後は (2049) の中央部での Cauchy 評価を $-z\,\partial_z F_0$ に適用したもの。積の一因子を指定するだけで上の裾の議論も変わらない。$m^2/n=L^{o(1)},\ \chi/n\le L^{.12+o(1)}$ なので (2050)–(2052) が (2048) を与える。$\square$
