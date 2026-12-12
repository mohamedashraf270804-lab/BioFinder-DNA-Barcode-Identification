// Optional batch accelerator. Same bit-vector recurrence as core.py.
// Input is validated by full_run.py. Long integers are arrays of 64-bit limbs.
#include <iostream>
#include <vector>
#include <string>
#include <cstdint>
#include <chrono>
using namespace std;
using Word = uint64_t;

struct Pattern {
    Word mask[128][11]{};
    int n, blocks;
    Word endbit;
    explicit Pattern(const string &q): n(q.size()), blocks((n+63)/64),
        endbit(Word(1)<<((n-1)%64)) {
        for(int i=0;i<n;i++) mask[int(q[i])][i/64] |= Word(1)<<(i%64);
    }
    int distance(const string &s) const {
        Word pos[11],neg[11]{};
        for(int j=0;j<blocks;j++) pos[j]=~Word(0);
        int score=n;
        for(char c:s){
            Word carry=0,cu=1,cd=0,up=0,down=0;
            for(int j=0;j<blocks;j++){
                Word x=mask[int(c)][j]|neg[j], p=pos[j];
                Word add=(x&p)+p;
                Word sum=add+carry;
                carry=(add<p)||(sum<add);
                Word diag=(sum^p)|x;
                up=neg[j]|~(diag|p);
                down=p&diag;
                Word shifted=(up<<1)|cu;
                neg[j]=shifted&diag;
                pos[j]=(down<<1)|cd|~(shifted|diag);
                cu=up>>63;
                cd=down>>63;
            }
            score+=bool(up&endbit)-bool(down&endbit);
        }
        return score;
    }
};
int main(){
    int m,n;
    cin>>m>>n;
    vector<string> refs(m),queries(n);
    for(auto &s:refs)cin>>s;
    for(auto &s:queries){cin>>s;if(s.empty()||s.size()>704)return 1;}
    vector<vector<int>> result(n,vector<int>(m));
    vector<double> elapsed(n);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<n;i++){
        auto start=chrono::steady_clock::now();
        Pattern pattern(queries[i]);
        for(int j=0;j<m;j++)result[i][j]=pattern.distance(refs[j]);
        elapsed[i]=chrono::duration<double>(chrono::steady_clock::now()-start).count();
    }
    for(int i=0;i<n;i++){
        cout<<elapsed[i];
        for(int d:result[i])cout<<' '<<d;
        cout<<'\n';
    }
}
