# 420　疎な密度でも同時更新を途中まで展開する

$t$ と $G\subseteq G_t$ を固定する。検査対象 $W'$ は (1921) を満たす $G$ 上の関数。全空間上の $W$ を $G$ に周辺化したものも、この条件を Jensen から満たす。$R\subseteq G$ に具体的な値を固定して
$$
 D_R(i)=\mathbb E_{y_p\in B_p(i),\ p\in G\setminus R}
                        W'(y_R,y_{G\setminus R})\qquad(i\le t)    \tag{1928}
$$
とする。平均は独立一様である。停止時点以降はその値を凍結する。$G$ の各法は最終時刻 $t$ に活動するのでそれ以前に $B_p$ が空にならない。
$$
  \prod_{p\in G}\frac{p-1}{s_p(i)}
  \le \prod_{p\in G}\frac{2L}{s_p(t)}
  \le\frac{(2C_2 L)^{|G|}}{|G|!}
  =X^{o(1)} .                                                 \tag{1929}
$$
最後は $|G|=O(K)$ から上界として読む。従って $|R|\le4n$ なら、どのような履歴でも $|D_R(i)|\le X^{o(1)}$。$W'$ を $|W'|$ としても同じ。

## 420.1　一回の変化

停止前の $i<t$、$s_p=s_p(i)$、$E_i=(G\setminus R)\cap G_i$ とおく。$p\in E_i$ では $s_p\ge2$。一座標の平均の変化は、新しく読む値 $Y_p$ を用いると
$$
   \frac{s_p}{s_p-1}1_{y_p\ne Y_p}
          =1+\frac{1-s_p1_{y_p=Y_p}}{s_p-1}=1+\delta_p(y_p)
$$
という密度比の乗算である。$\mathbb E_p$ を $B_p$ 上の平均として、$|R|<n$ のとき
$$
 \begin{split}
   D_R(i+1)-D_R(i)
    &=\sum_{\substack{\varnothing\ne J\subseteq E_i\\|J|\le n}} U_{i,J}
                         +O(X^{-\alpha+o(1)}),\\
 U_{i,J}
    &=\left(\prod_{p\in J}\frac{-(1-\mathbb E_p)}{s_p-1}\right)
                     D_{R\cup J}(i)(y_R,Y_J).
 \end{split}                                                  \tag{1930}
$$
$(1-\mathbb E_p)$ は変数 $Y_p$ に作用する。従って各 $U_{i,J}$ は独立一様の基準の下で各変数について平均が零であり、
$$
 |U_{i,J}|\le a_{i,J}
   :=\max_{y_J\in\prod_{p\in J}B_p(i)}|D_{R\cup J}(i)(y_R,y_J)|
                          \prod_{p\in J}\frac{2}{s_p-1}.       \tag{1931}
$$
凍結後は $U_{i,J}=a_{i,J}=0$ としてよい。

## 420.2　次数の高い尾

(1930) で全次数を展開すれば恒等式だが、$n$ 次までしか展開しない。$E_i$ に順を入れ、$\delta_p$ を $n+1$ 個選んだ時点でその項を止め、以後の $1+\delta_p$ は積のまま残す。残りの倍率は
$$
 \prod_{p\in E_i}\frac{s_p}{s_p-1}
    \le\exp\left(\sum_{p\in E_i}\frac1{s_p-1}\right)
    \le\exp(O(v)).
$$
実際 $i$ の活動法で (1922) が成り立つ。固定した $J$、$|J|=n+1$ の項を絶対値で積分すると
$|\delta_p|\le(1+s_p1_{y_p=Y_p})/(s_p-1)$ を使って、追加の指定は高々 $n+1$ 個で済む。指定ごとに $s_p$ は平均の $1/s_p$ と消える。(1929) と (1921) の後半より、全てを合わせ
$$
 X^{o(1)}
  \sum_{|J|=n+1}\prod_{p\in J}\frac{2}{s_p-1}
 \le X^{o(1)}\frac{(C v)^{n+1}}{(n+1)!}
 = X^{-\alpha+o(1)} .                                        \tag{1932}
$$
従って切捨ては $Y$ の実際の分布によらず常に正当である。特に $W'$ のごく少数の点で値が $X$ のべきほど大きくてもよい。
