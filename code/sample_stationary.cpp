#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

// Uniformized open-chain clocks. Rates are represented in twentieths.
void event(std::vector<unsigned char>& s,int atom,int entry,int exit_rate,int kill) {
    int n=s.size(), cut=20*(n-1);
    if(atom<cut) {
        int j=atom/20;
        if(s[j] && !s[j+1]) {s[j]=0;s[j+1]=1;}
    } else if(atom<cut+entry) s.front()=1;
    else if(atom<cut+entry+exit_rate) s.back()=0;
    else if(kill) s[n/2]=0;
}

int main(int argc,char**argv) {
    if(argc!=2 && argc!=3)return 1;
    bool phases=argc==3 && std::string(argv[2])=="phases";
    bool weak=argc==3 && std::string(argv[2])=="weak";
    if(argc==3 && !phases && !weak)return 1;
    std::ofstream out(argv[1]);
    out<<"n,alpha,kappa,";
    if(phases || weak)out<<"exit_rate,";
    out<<"rep,blocks,left_density,right_density,left_current,right_current,origin\n";
    std::mt19937_64 seeds(weak ? 130289 : (phases ? 130288 : 130287));
    std::vector<int> sizes=phases?std::vector<int>{129,257}:std::vector<int>{65,129,257};
    std::vector<int> entries=phases?std::vector<int>{4,8}:std::vector<int>{4,8,10};
    std::vector<int> kills=phases?std::vector<int>{20}:std::vector<int>{5,20};
    if(weak) {
        sizes={65,129};
        entries={4,8,16};
        kills={2};
    }
    for(int n:sizes) for(int entry:entries) for(int kill:kills)
    for(int exit_rate:(weak ? std::vector<int>{1,3,5} :
                      phases ? std::vector<int>{1,2,3} : std::vector<int>{20-entry})) {
        for(int rep=0;rep<64;++rep) {
            // Old blocks are replayed exactly, new blocks extend only into the past.
            std::vector<uint64_t> blocks{seeds()};
            std::vector<unsigned char> lower(n),upper(n);
            while(true) {
                std::fill(lower.begin(),lower.end(),0);
                std::fill(upper.begin(),upper.end(),1);
                for(auto it=blocks.rbegin();it!=blocks.rend();++it) {
                    std::mt19937_64 rng(*it);
                    std::uniform_int_distribution<int> select(0,20*(n-1)+entry+exit_rate+kill-1);
                    for(int t=0;t<n*n;++t) {
                        int atom=select(rng);
                        event(lower,atom,entry,exit_rate,kill);
                        event(upper,atom,entry,exit_rate,kill);
                    }
                }
                if(lower==upper)break;
                auto old=blocks.size();
                for(size_t j=0;j<old;++j)blocks.push_back(seeds());
            }
            double l=0,r=0,jl=0,jr=0;
            int count=0;
            for(int k=n/8;k<n/4;++k) {
                int h=n-1-k;
                l+=lower[k];r+=lower[h];
                jl+=lower[k]*(1-lower[k+1]);
                jr+=lower[h]*(1-lower[h+1]);
                ++count;
            }
            out<<std::setprecision(10)<<n<<','<<entry/20.<<','<<kill/20.<<',';
            if(phases || weak)out<<exit_rate/20.<<',';
            out<<rep<<','<<blocks.size()
               <<','<<l/count<<','<<r/count<<','<<jl/count<<','<<jr/count<<','<<int(lower[n/2])<<'\n';
        }
        out.flush();
    }
}
