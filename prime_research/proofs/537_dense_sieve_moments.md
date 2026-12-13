# 537　全ての小素数でふるうと、三次の係数は平方になる

$Q$ が $p\le h$ を全て含むとする。大きい素数の含め方には制約がない。$\delta,\lambda,m_j$ は第536章と同じ。$h\to\infty$ とし、
$$
       \tau=\delta\log h\le e^{-\gamma}+o(1),\qquad
       \eta_h=\frac{(\log\log h)^{12}}{\log h}.
$$

**定理。** この法の族に一様に
$$
 \boxed{\quad m_2=\lambda(1-\tau+O(\delta)),\qquad
 m_3=\lambda\left[\left(1-\frac32\tau\right)^2+
                     O(\delta+\tau^2\eta_h)\right].\quad}
 \tag{2295}
$$
とくに $e^{-\gamma}<2/3$ より三次は最終的に正で、$\lambda$ の定数倍以上である。$\lambda\to\infty$ のとき $k\ge1$ 固定で
$$
 \begin{aligned}
 m_{2k}&\sim\mu_{2k}(1-\tau)^k\lambda^k,\\
 m_{2k+1}&\sim\binom{2k+1}3\mu_{2k-2}
                  \left(1-\frac32\tau\right)^2(1-\tau)^{k-1}\lambda^k .
 \end{aligned}\tag{2296}
$$
例えば $Q=\prod_{p\le h^a}p$、$a\ge1$ 固定なら $\tau$ を $e^{-\gamma}/a$ に置き換えられる。

## 537.1　証明

$K_j$ を全素数の積に対する量、$K_j^{[Q]}$ を $Q$ の素因数に限った量とする。第516章により
$$
 K_1=h,\quad K_2=-h\log h+O(h),\qquad
 K_3=\tfrac94 h\log^2h+O(h\log^2h\,\eta_h).
$$
最後に de la Bretèche 第1.1定理を使った。$h\ge4$ とする。相異なる $j$ 個の位置に対し、除いた $p>h$ の因子は位置に無関係なので、第510章の $M_j$ に
$$
 b_j=\prod_{p\nmid Q}\frac{(1-1/p)^j}{1-j/p}
$$
を掛ければ $Q$ に限った和となる。$j\le3$ では
$$
 b_1=1,\quad b_2=1+O(1/h),\quad b_3-1-3(b_2-1)=O(1/h^2).
$$
実際、$\log b_j=\binom j2\sum_{p\nmid Q}p^{-2}+O(h^{-2})$ である。従って
$$
 \begin{aligned}
 K_2^{[Q]}&=b_2 K_2+(b_2-1)h^2=K_2+O(h),\\
 K_3^{[Q]}&=b_3 K_3+3(b_3-b_2)h K_2+(b_3-3b_2+2)h^3
           =K_3+O(h\log h).
 \end{aligned}
$$
この三項の相殺を使わず $M_3$ の誤差だけを取ると $h^2$ の尺度になってしまう。

$m_2=\lambda+\delta^2 K_2^{[Q]}$、
$m_3=\lambda+3\delta^2 K_2^{[Q]}+\delta^3 K_3^{[Q]}$ である。$1-3\tau+(9/4)\tau^2$ は平方なので (2295) を得る。Mertens の積と (2294) から (2296) が従う。$\square$

## 537.2　他の密度と、何を予測したか

$\lambda=O(1)$ のときは第536章の証明で $\delta^l K_l^{[Q]}=O_j(\lambda^2 h^{-1+\epsilon})$（$2\le l\le j$）である。従って任意の固定 $j\ge2$ で
$$
 m_j=\sum_{\substack{\pi\in\Pi_j\\\text{一元の組なし}}}\lambda^{|\pi|}
          +O_{j,\epsilon}(\lambda^2 h^{-1+\epsilon}).
$$
括弧のない主項は Poisson 分布の中心モーメントである。この部分は一般の $Q$ でもよい。$\lambda$ が有界なら定数はその上限にも依存する。

(2295) は人工世界の密度と区間長の両方を変えたときの予測である。小素数が残す揺れに、後から独立に通す操作を加えれば、その通過確率を $\delta$ に掛けた同じ式となる。平方の $9/4$ は三点の特異級数から来た。素数組予想は用いていない。通常の素数間隔で $\tau=2/3$ 付近まで予測を延長するには、この証明の範囲を大きく越える。
