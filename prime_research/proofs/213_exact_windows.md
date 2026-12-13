# 213　短い列、その次の空白、ちょうど指定数の窓

$L=\log X,\ v=\log L$。$a$ は法 $q$ の任意の既約類。$m$ は非負整数、
$$
 0<h\le L,\qquad h\le\lambda L,\qquad
 d'=\frac h{\varphi(q)L},\quad
 r'=\frac{m+\lambda-2\sqrt{m d'}}{R_*},\quad
 D'=1+\log^+\frac1{(1+m+\lambda)d'} .
$$
$R_*=5117/20000$。$d'\le\lambda$ なので $r'\ge0$。

**定理213.** 十分大きい全ての $X$ で
$$
 \boxed{\qquad \frac h q\ge v^{1020} e^{r'}\qquad}\tag{1228}
$$
なら、次を満たす異なる先頭素数 $p_i\in[X,3X]$ が
$$
 \boxed{\qquad \frac X h\exp(-C e^{r'}D')\qquad}\tag{1229}
$$
個以上ある。$C,c>0$ は絶対定数である。
$$
 \begin{gathered}
 p_i,\ldots,p_{i+m}\equiv a\bmod q,\qquad
 p_{i+m}-p_i\le h,\qquad
 p_{i+m+1}-p_i>\lambda L+h,\\
 p_{i+j}-p_{i+j-1}\ge c h/(1+m+\lambda)^4
 \quad(1\le j\le m).
 \end{gathered}\tag{1230}
$$
従って $(p_i,p_i+y]$ は全ての $h\le y\le\lambda L$ について**同時に、ちょうど $m$ 個**の素数を含む。整数の起点 $n\in[X,3X]$ に対する $(n,n+y]$ でも同じ個数と剰余条件を満たす異なる $n$ が
$$
 X\exp(-C e^{r'}D')\tag{1231}
$$
個以上ある。$C$ は増やしてよい。

**証明。** $1+m+\lambda\asymp1+r'$、$m+\lambda\ll v$。$n\equiv0\bmod q$ とし、
$$
 E=\{1\le s\le h:s\equiv a\bmod q\},\qquad
 F=\{1\le s\le(\lambda+C_9)L+2h:(s,q)=1\}\setminus E
$$
とする。$C_9$ は十分大きい固定定数。第209章の目標を $m+1$ とする。$E$ の項数は $h/q+O(1)$、$d=d'(1+O(q/h))$。$m+1\ge d$ は、$m=0,\ \varphi(q)=1,\ h$ が $L$ に極めて近い場合を除いて成り立つ。端で $d>1=m+1$ なら $E$ の末尾を一項減らし、$F$ に移す。$d+d_0=\lambda+C_9+2h/L+O(q K(q)/L)$ であるから
$$
 r=r'+C_9/R_*+O(1).
$$
ここで $q K(q)/L\ll v^{-1019}$、$\sqrt{m+1}-\sqrt m\le1$ を使った。よって $C$ を例えば $10$ とした (1210) を $C_9$ の選択と十分大きい $X$ で満たす。$F$ は各既約類ごとに一つの長い等差数列である。

$E$ を $k=\lceil 10 r^4\rceil$ 個の連続する小箱にほぼ等分する。各小箱に $v^{1000}$ 項以上あり、同じまたは隣り合う小箱の対の合計の大きさは $3k(|E|/k+1)^2\le |E|^2/r^4$。従って第209章でそれらの対を禁止できる。$1+\log^+(1/(rd))\ll D'$ を用いると、少なくとも
$$
 (X/q)\exp(-C_{10}e^{r'}D')
$$
個の $n$ で $n+E$ に $m+1$ 個以上の素数があり、その間隔は $\gg h/(1+m+\lambda)^4$、$n+F$ には素数がない。非既約位置にも素数はない。最後の $m+1$ 個のうちの先頭を $p_i$ とすれば (1230) となる。$p_i$ を固定したとき、それに対応する $n$ は高々 $|E|\ll h/q$ 個なので (1229) が従う。

各 $p_i$ の直後 $0\le n-p_i\le c h/(2(1+m+\lambda)^4)$ の整数は、次の素数より前であり、$(n,n+y]$ に $p_{i+1},\ldots,p_{i+m}$ だけを持つ。$m=0$ の場合も同様。これらの起点の集合は互いに重ならず、一つにつき $\gg h/(1+m+\lambda)^4$ 個ある。最後の損失を定数に入れ (1231) を得る。$\square$

## 213.1　特に一つの窓を調べるとき

$q=1$、$h=\lambda L,\ \lambda\le1$ とすれば $r'=(\sqrt m-\sqrt\lambda)^2/R_*$ となる。$\lambda=1$ で $m$ を増やすと、
$$
 m\le (1+\sqrt{R_*(v-1020\log v)})^2
$$
の範囲で、ちょうど $m$ 個という頻度の下界を (1229),(1231) により与える。$m$ と $\lambda$ が固定なら $\lambda$ の大小を問わず、$h=\min(1,\lambda)L$ とすれば (1228) は最終的に成り立つ。第178章の正の下極限を再び得て、定数の依存性も改善される。

第185章との使い分けもある。$h=L^\alpha$ で $\alpha<1$ を固定し、$\lambda$ も $v$ とともに増やす場合には、二つの費用を異なる上限で扱った (1101) と第206章の方が広い範囲を扱えることがある。ここでは二つを同じ $B$ で扱い、(1229) に現れる指数の余分な $v$ や $m$ を取り除いた。
