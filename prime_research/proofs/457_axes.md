# 457　どの法も右辺と互いに素な和へ

## 457.1　3 の扱いと共通の因子

$R$ を $h$ の相異なる奇素因数の積とし、$r\mid R$ に $b(r)=\prod_{p\mid r}1/(p-2)$。$t\in\{0,1\}$ の各々で、平方因子を持つ数では零とする乗法的な重み $\lambda_t$ を
$$
 \lambda_t(p)=
 \begin{cases}
  1/(p-3)&p\ge5,\ p\nmid h,\\
  t&p=3,\ 3\nmid h,\\
  0&\text{他}.
 \end{cases}\qquad
 f_t(n)=\sum_{d\mid n}\lambda_t(d),\quad C_t(M)=\sum_{j=1}^{M-1}f_t(j) f_t(M-j)
 \tag{2061}
$$
で定義する。$\lambda_t(1)=1$。$A_p=p(p-2)/(p-1)^2$、$B_p=p(p-3)/((p-1)(p-2))$ とおけば
$$
 \frac{A_3(h)}{\Sigma(h)}
 =2\prod_{p\mid R} A_p\!
     \prod_{\substack{p\ge5\\p\nmid h}} B_p
  \sum_{r\mid R} b(r)
  \begin{cases}
   C_0(M_r)&3\mid h,\\
   \tfrac32[C_1(M_r)-C_0(M_r)]&3\nmid h,
  \end{cases}\quad M_r=h/(2r).
 \tag{2062}
$$
実際に奇数 $a$ は消え、偶数 $a$ には 2 が付く。奇素数 $p\mid h$ の局所因子は $A_p(1+1_{p\mid a}/(p-2))$。展開して $a=2rj,\ h-a=2r(M_r-j)$。$5\le p\nmid h$ の局所因子は $B_p$ 倍の
$(1+1_{p\mid a}/(p-3))(1+1_{p\mid h-a}/(p-3))$。最後に $3\nmid h$ での局所因子は $\tfrac32(1_{3\mid a}+1_{3\mid h-a})$ となり、二項は同時に立たないので差で取り出せる。

## 457.2　共通の評価

第458〜461章で次を示す。$1\le M\le h$ の各素因数が $h$ を割れば同じ評価となる。以下 $t$ を省略して
$$
 P=\prod_p(1+2\lambda(p)/p),\quad
 V_0=\prod_p(1-1/p)(1+\lambda(p)).
$$
主張は
$$
 C_t(M)=MP-V_0\log M+O(L^\theta l^{O(1)}).
 \tag{2063}
$$
まず二つの基本的な道具を準備する。$\lambda=v*\ell_{-1}$ と Dirichlet 畳み込みし、$\ell_{-1}(n)=1/n$。そうすると
$$
 v(p)=\lambda(p)-1/p,\quad v(p^2)=-\lambda(p)/p,\quad v(p^k)=0\ (k\ge3),
 \qquad \sum_i v(i)=V_0.
$$
大きな $h$ について
$$
 \sum_i |v(i)| i^{1/l}\ll l^{O(1)},\qquad
 \sum_{x<n\le2x}\lambda(n)\ll 1,\qquad
 \sum_{n\le x}\lambda(n)=V_0\log x+O(l^{O(1)})\quad(x\ge1).
 \tag{2064}
$$
一つ目は $p\nmid 6h$ の項が $O(p^{-2+2/l})$ だから、あとは $\sum_{p\mid h}p^{-1+1/l}$ を抑えればよい。$p\le L^2$ は Mertens の評価で $O(\log l)$、残りは個数 $O(L)$ より $O(1)$。二つ目は全ての $p\ge5$ を許し 3 も重み 1 で許す優関数で同じ展開をすれば $\sum|v_{\rm maj}|=O(1)$。三つ目は調和和 $\log(x/i)+O(1)$ を使って $\sum|v(i)|\log(2i)\ll l^{O(1)}$ で誤差をまとめる。

## 457.3　二つの軸

$\psi(y)=y-\lceil y\rceil+\tfrac12$ とする。整数上の値は $+\tfrac12$。$d,e$ が互いに素で $M$ とも互いに素なら
$$
 \#\{x,y\ge1:dx+ey=M\}
 =\frac{M}{de}-\psi(M\bar e/d)-\psi(M\bar d/e).
 \tag{2065}
$$
$\bar e$ は $d$ を法とする逆元。法 1 では 0 と約束する。実際 $y$ と $x$ の最小**正**剰余を $y_0,x_0$ とすれば右辺は $1+(M-dx_0-ey_0)/(de)$。第二項は $-1$ 以上の整数で、二つの非負整数への分け方を数えたものに等しい。

$W$ を $M$ 以上の最小の 2 の冪とする。$C_t$ の展開で $d,e\le W$ としてよく、台にある $d,e$ は $M$ と互いに素。$(d,e)>1$ は解がない。第一項を無限まで延ばした誤差は (2064) より $O(1)$ で主項は $MP$。二項の鋸歯関数は対称である。$d=1$ の分が二倍で $-\sum_{e\le W}\lambda(e)=-V_0\log M+O(l^{O(1)})$。よって (2063) に残るのは
$$
 U=\sum_{\substack{1<d\le W,\ 1\le e\le W\\(d,e)=1}}
 \lambda(d)\lambda(e)\psi(M\bar e/d)
 \ll L^\theta l^{O(1)}.
 \tag{2066}
$$
ここでは整数に当たらない。後で畳み込みを展開した途中では整数にも当たるので $\psi$ の定義を保つ。
