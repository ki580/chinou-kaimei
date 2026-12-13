# 355　短い区間で全ての周波数を同時に扱うための積分

第313章では、素数の位置をずらして重ねた回数を測るのに、入力の大きさと同程度に長い観測幅を使った。ここでは、幅を入力の**任意の正の冪よりも短く**できるかを問う。以下の三章は第350章の GRH を置く。

$X$ は大きな整数、$L=\log X,\ v=\log L$、$1\le H\le X/2$ は整数、$2\le Q\le H^{1/12}$。
$$
 A_Q(n)=\sum_{r\le Q}\frac{\mu(r)c_r(n)}{\varphi(r)},\qquad
 f(n)=1_{[X/2,2X]}(n)\big(\theta(n)-A_Q(n)\big),\qquad
 \theta(n)=(\log n)1_{n\ {\rm prime}} .
$$
$c_r(n)=\sum_{a\bmod r}^*e(an/r)$、$e(t)=\exp(2\pi i t)$。以下、定数 $C$ は行ごとに変わってよい。

**補題355（GRH）。** $g_1,\ldots,g_H$ は任意の複素数とする。
$$
 \begin{split}
 \sup_{\alpha\in\mathbb R}
   \int_{\alpha-1/(2H)}^{\alpha+1/(2H)}
      \left|\sum_n f(n)e(\beta n)\right|^2\,d\beta
            &\ll X L^C Q^{-2},\\
 \sum_y\left|\sum_{s=1}^H g_s f(y-s)\right|^2
            &\ll X H L^C Q^{-2} \sum_s |g_s|^2 .
 \end{split} \tag{1735}
$$
$1/\log n$ を $f$ に掛けてもよい。

## 355.1　短い指標和から短い加法和へ

$h$ は $H/3$ と $H$ の間の整数（小さい $H$ は自明）。全ての $\alpha$ に
$$
 \sum_t\left|\sum_{t<n\le t+h}f(n)e(\alpha n)\right|^2
                   \ll X h^2 L^C Q^{-2} .
 \tag{1736}
$$
$t$ は全ての整数を走る。以下の議論では $[X/2,2X]$ を任意の部分区間に替えられる。

Dirichlet の近似により $\alpha=a/q+\eta$、$(a,q)=1,\ 1\le q\le\sqrt h,\ |\eta|\le 2/(q\sqrt h)$。$\chi$ が法 $q$ の指標のとき
$$
 \sum_t\left|\sum_{\substack{t<n\le t+l\\ n\in I}}
      (\theta(n)\chi(n)-1_{\chi=\chi_0})\right|^2
                          \ll X l L^C ,\qquad 1\le l\le h ,
 \tag{1737}
$$
$I\subset[X/2,2X]$ は区間。まず $\Lambda$ と原始指標では第351.1節 (1724) の証明がこの範囲でそのまま有効である。$I$ の切断は例えば、長さ $l$ を長さがその二倍未満の 2 冪の区間に延ばし、$t$ を起点とする二進分解で処理する。各長さ $a'$ で端に沿う二つ以下の和を使い、全 $O(l/a')$ 個の小区間の二乗和を上から使う。従って各段 $O(Xl L^2)$ で対数の損だけでよい。$[X/2,2X]$ 外に延びる区間は、$l\le X/16$ に分割してから行い、開始点が $X/4$ 以上のものだけ使えばよい。高冪は各 $l$ 区間に $O(L(1+l/\sqrt X))$ 個、全体で $O(\sqrt X L)$ 個であるから、その寄与も (1737) 以内。$q<X/2$ なので素数だけにすれば誘導による差はない。

区間 $h$ を長さ $\asymp h/(1+|\eta|h)$ の $J=O(1+|\eta|h)$ 個に分けて部分和変換する。各区間の二乗平均は (1737) の右辺の定数倍でよい。例えば全ての接頭和の $L^2(dt)$ ノルムの上界を位相の全変動に掛ければよい。Cauchy で合わせると $O(XhJ L^C)$。$e(an/q)$ を単元上で乗法指標に展開し、係数二乗和が 1、主係数が $\mu(q)/\varphi(q)$ であることから
$$
 \sum_t\left|
 \sum_{\substack{t<n\le t+h\\n\in I}}\!
 \big(\theta(n)e(\alpha n)-\tfrac{\mu(q)}{\varphi(q)}e(\eta n)\big)
                 \right|^2
 \ll X h q J L^C\ll X h^{3/2} L^C .
$$
$q>Q$ なら主項の二乗和は $O(X h^2 L^C/Q^2)$。$q\le Q$ ならこれを次の項と相殺する。

## 355.2　有理周波数との相殺

$A_Q(n)$ の $e(-an/q)$ 成分以外では、周波数は $\alpha$ と反対符号で比較しても法 1 での距離が $\ge 1/(2rq)$ ある。これは $2Q/\sqrt h<1/2$ による。各項の幾何級数を絶対値で足せば、区間一つで $O(q Q^2)$。二乗和は $O(X h Q^4)$ で (1736) に十分である。これで (1736) が従う。$I$ について一様なので部分和変換により $1/\log n$ を掛けることもできる。

## 355.3　任意の係数へ

(1736) で $h=H$ として Plancherel を使うと、$|\beta-\alpha|\le1/(2H)$ で幾何級数の絶対値が $\ge 2H/\pi$ であることから (1735) 上段を得る。$G(\beta)=\sum_s g_s e(\beta s)$ とし、単位円を $H$ 等分した区間を $J$ とする。
$$
       \sum_J \sup_J |G|^2
       \le H\int |G|^2 + 2\int|GG'|
       \ll H \sum_s |g_s|^2
$$
である。再び Plancherel と上段で下段を得る。$\square$

この評価では、$f$ の Fourier 変換の最大値だけを押さえても不十分である。長さ $1/H$ の弧内で**二乗の積分**を押さえたので、$X/H$ の損失が生じない。$g_s$ は別の原点における一つまたは複数の素数列、さらに任意の観測マスクを含んでよい。ただし和を取る $y$ には依存しない。
