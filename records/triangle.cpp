// k nonattacking queens on an n by n board. All k in one traversal.
// g++ -O3 -march=native -std=c++17 -fopenmp triangle.cpp -o triangle
// ./triangle 14               (optional OpenMP, upper limit 15)
// Every visited branch has an increasing list of occupied rows.
// At most sum_k binom(15,k)^2 k! nonattacking-rook positions, below 2^64.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <array>
#include <vector>
#include <algorithm>
using Count = std::uint64_t;
using Mask = std::uint32_t;
using Row = std::array<Count, 16>;
struct State { int k; Mask col, left, right; unsigned weight; };
static inline unsigned size_of(Mask x) { return __builtin_popcount(x); }

// left and right give diagonal exclusions in the current row.
static inline State advance(State s, Mask bit) {
    return {s.k + int(bit!=0), s.col|bit, (s.left|bit)<<1,
            (s.right|bit)>>1, s.weight};
}
static void count_tail(int remaining, Mask all, State s, Row &out) {
    Mask a = all & ~(s.col|s.left|s.right);
    if (remaining==2) {
        Mask b = all & ~(s.col|(s.left<<1)|(s.right>>1));
        // One queen in each of the last two rows. Remove equal
        // columns and the two possible unit diagonal offsets.
        unsigned u=size_of(a), v=size_of(b);
        unsigned two=u*v-size_of(a&b)-size_of((a<<1)&b)-size_of((a>>1)&b);
        out[s.k]+=s.weight;
        out[s.k+1]+=s.weight*(u+v);
        out[s.k+2]+=s.weight*two;
        return;
    }
    count_tail(remaining-1, all, advance(s,0),out);
    while(a) {
        Mask bit=a&-a;
        a-=bit;
        count_tail(remaining-1,all,advance(s,bit),out);
    }
}
static Row triangle_row(int n) {
    Row row{};
    if (n<2) { row[0]=1; row[1]=n; return row; }
    Mask all=(1u<<n)-1;
    std::vector<State> tasks={{0,0,0,0,1}};
    int split=std::min(n-2,4);
    for(int i=0;i<split;++i) {
        std::vector<State> more;
        for(State s:tasks) {
            more.push_back(advance(s,0));
            Mask a=all&~(s.col|s.left|s.right);
            while(a) {
                Mask bit=a&-a;
                a-=bit;
                State t=advance(s,bit);
                // Only reflect the first queen. A central queen has weight one.
                if (s.k==0) {
                    int j=__builtin_ctz(bit);
                    if (2*j>n-1) continue;
                    if (2*j<n-1) t.weight=2;
                }
                more.push_back(t);
            }
        }
        tasks.swap(more);
    }
    std::vector<Row> totals(tasks.size(),Row{});
    #pragma omp parallel for schedule(dynamic,8)
    for(int i=0;i<(int)tasks.size();++i)
        count_tail(n-split, all, tasks[i],totals[i]);
    for(auto &a:totals) for(int j=0;j<=n;++j) row[j]+=a[j];
    return row;
}
int main(int argc, char **argv) {
    int m=argc==2?std::atoi(argv[1]):14;
    if(m<0||m>15) return 1;
    for(int n=0;n<=m;++n) {
        Row a=triangle_row(n);
        for(int k=0;k<=n;++k)
            std::cout << n*(n+1)/2+k << " " << a[k] << "\n";
        std::cout.flush();
    }
}
