# 418　少数の座標での情報から同時消去を扱う補題

$L,v,K$ は第416章のもの。$\mathcal P$ を $2L$ 以下の素数の任意の集合とし、$\Omega_p=\mathbb F_p^\times$、$\Omega=\prod_{p\in\mathcal P}\Omega_p$。平均は無条件と書いたらこの独立一様確率の平均である。$\mathbb E(F\mid R)$ は $R\subseteq\mathcal P$ の座標を指定し、残りを無条件平均した関数を表す。指定の具体値があるときは引数として添える。

## 418.1　初期条件

$g\ge0,\ \mathbb E g=1$ を密度とする。以下の条件を仮定する。
$$
 g=g_0+W,\quad
 g_0=1+\sum_{\chi}c_\chi\chi,\quad
 \sum_{\chi}|c_\chi|\le C_0.                               \tag{1920}
$$
$g_0$ は実数値、$\chi$ は積群の非自明指標。$\chi$ が非自明な座標の集合を $I_\chi$、$k_\chi=|I_\chi|$ とする。$k_\chi<v^2/2$ の係数の絶対和は、高々一個の指標 $\chi^\circ$ を除き $\le\exp(-L^{1/7})$。そのような例外があれば $k_\circ\to\infty$。例外は $k_\chi\ge v^2/2$ の側に一個設けてもよいが、両側合わせて一個まで。

十分小さい固定 $\alpha>0$、$n=\lfloor\alpha K\rfloor$ に対し
$$
 \max_{|R|\le4n}\|\mathbb E(W\mid R)\|_\infty\le X^{-\alpha},
 \qquad
 \max_{|R|\le4n}\|\mathbb E(|W|\mid R)\|_\infty\le C_1 .      \tag{1921}
$$
後半は $g$ の非負性からも出る。**全座標における $g$ の最大値には仮定を置かない**。第417章で $\mathcal Y$ 上一様の像を $g$ とすれば、$p\in\mathcal P$ の積を割る導手 $d\le X^\kappa$ の指標で (1920) を作り、$\alpha<\kappa/10$ とすればよい。$d>\exp(v^3)$ なら $k_\chi\ge v^2/2$、例外が残れば $k_\circ\to\infty$。$4n$ 座標以下の積は $X^\kappa$ 以下なので、指標直交性から (1921) の最初の左辺は厳密に零。

## 418.2　消去の規則

あらかじめ各時刻 $1\le i\le T\le C_2 L$ の活動集合 $G_i\subseteq\mathcal P$ を決め、各 $p$ の活動は高々 $p-1$ 回とする。$B_p$ は初めは $\Omega_p$。各時刻の開始時の大きさを $s_p(i)$ とする。活動中の法の間で
$$
  \#\{p\in G_i:s_p(i)=l\}\le C_2\qquad(l\ge1) .             \tag{1922}
$$
定数は固定。時刻 $i$ には $g$ の分布から、活動中の全座標で $Y_p\in B_p$ という条件で一点 $Y$ を引く。この条件の確率が 0 なら失敗。全ての $p\in G_i$ で $Y_p$ を $B_p$ から消す。従って $s_p(i)=p-1-\#\{r<i:p\in G_r\}$ は決定論的。活動期間が連続でなくてもよい。

$R\subseteq G_i$ で任意の値を指定し、$G_i\setminus R$ では各 $B_p$ 上の一様平均、$G_i$ の外では無条件平均を取る操作を $\mathcal A_{i,R}$ と呼ぶ。指定値は $B_p$ に属さなくてもよい。

**補題案418。** $m=\lfloor\alpha K/10\rfloor,\ \tau=\alpha/100$ とする。確率 $1-o(1)$ で過程は最後まで進み、全時刻において
$$
 \begin{split}
   \max_{R\subseteq G_i,\ |R|\le m}
                  \|\mathcal A_{i,R}W\|_\infty &\le X^{-\tau},\\
   \max_{R\subseteq G_i,\ |R|\le 1}
                  \|\mathcal A_{i,R}g-1\|_\infty &\le b_i+X^{-\tau},
              \qquad  \sum_i b_i=o(1). 
 \end{split}                                                \tag{1923}
$$
$b_i\ge0$ は確定的で、履歴に依らない。さらに (1921) を満たす実数値の試験関数 $W'$ を $X^{o(1)}$ 個まであらかじめ指定して、第一式を同時に成立させられる。各試験は一つの時刻 $t$ と $G\subseteq G_t$ を指定し、$G$ 上の関数を $B_p$ 上で平均するものでもよい。これは $G$ の外を無視する関数と同じである。

この補題を独立に述べた理由は、法全体の積を区間長以下とする必要がなく、桁数に比例する回数の適応選択を明示的に含むためである。第414章の全関数の最大値を使う証明とは別の方法が必要になる。
