// Compare three coupled open TASEPs. Each site's low, middle and upper
// occupations are separate bits. The color/queue checks use the resulting
// occupations, independently of the formula that predicts their bounds.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <fstream>
#include <string>
#include <stdexcept>
#include <vector>

using Count = int64_t;

struct Generator {
    uint64_t state;
    uint64_t next() {
        uint64_t z = (state += UINT64_C(0x9e3779b97f4a7c15));
        z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
        return z ^ (z >> 31);
    }
    uint64_t below(uint64_t n) {
        // Rejection makes the bounded integer choice exactly uniform under
        // independent uniform 64-bit draws.
        const uint64_t threshold = -n % n;
        for (;;) {
            uint64_t x = next();
            __uint128_t prod = (__uint128_t)x * n;
            if ((uint64_t)prod >= threshold) return uint64_t(prod >> 64);
        }
    }
};

void check(bool ok) {
    if (!ok) throw std::runtime_error("queue, order, or conservation check failed");
}

int bit(int word, int lane) { return (word >> lane) & 1; }
int red(int word) { return bit(word,2) - bit(word,1); }
int blue(int word) { return bit(word,1) - bit(word,0); }

struct Case { int n, a, b, k; Count sweeps; };
// Rates are specified in units of 1/256. Each sweep is one unit
// of expected continuous time in the uniformized chain.
const std::array<Case,11> cases = {{
    {63,1,255,1,65536},       {255,64,192,16,32768},
    {511,63,256,64,32768},    {511,64,256,64,32768},
    {511,65,256,64,32768},    {1023,127,129,127,16384},
    {1023,128,224,128,16384}, {1023,129,225,129,16384},
    {2047,48,225,256,16384},  {4095,32,253,4096,16384},
    {65535,61,218,24,65536}
}};

void run(int cycle, int row, uint64_t seed, const Case &parameters,
         std::ostream *checkpoints = nullptr, int stop_scan = 0) {
    const auto [n,a,b,k,sweeps] = parameters;
    const int origin = n / 2;
    const uint64_t bond_weight = 256ULL * (n - 1);
    const uint64_t total = bond_weight + 512 + k;
    const Count events = sweeps * (Count)total / 256;
    Generator rng{seed};
    std::vector<unsigned char> field(n);
    for (int i=0; i<n; ++i) {
        int u = rng.below(256);
        int low = u < a, upper = u < b, mid = i <= origin ? low : upper;
        field[i] = low | (mid << 1) | (upper << 2);
    }

    std::array<Count,3> entry{}, exit{}, killed{}, left{}, right{};
    std::array<Count,3> initial{};
    for (auto w: field) for(int j=0;j<3;++j) initial[j] += bit(w,j);
    Count q_left=0, q_right=0, bound_left=0, bound_right=0;
    Count peak_left=0, peak_right=0, peak_bound_left=0, peak_bound_right=0;
    Count special=0, scans=0, left_cross=0, right_cross=0;
    const Count scan_interval = std::max((Count)n*4, events/128);
    const Count stop_event = stop_scan
        ? std::min(events, scan_interval * stop_scan) : events;
    Count next_scan=scan_interval;
    for (Count t=1; t<=stop_event; ++t) {
        uint64_t choice = rng.below(total);
        if (choice < bond_weight) {
            const int i = choice >> 8;
            const int moved = field[i] & ~field[i+1];
            field[i] ^= moved;
            field[i+1] ^= moved;
            if (i == origin-1 || i == origin) {
                auto &cross = i == origin-1 ? left : right;
                for (int j=0;j<3;++j) cross[j] += bit(moved,j);
                const int net = bit(moved,2) - bit(moved,0);
                if (i == origin-1) {
                    left_cross += net != 0;
                    q_left -= blue(moved);
                    bound_left = std::max<Count>(0, bound_left-net);
                } else {
                    right_cross += net != 0;
                    q_right += red(moved);
                    bound_right = std::max<Count>(0, bound_right+net);
                }
                ++special;
            }
        } else {
            choice -= bond_weight;
            if (choice < 256) {
                // Equal entry clocks for the low and middle reservoirs.
                const int mask = (choice<(unsigned)a ? 3 : 0) | (choice<(unsigned)b ? 4 : 0);
                const int added = mask & ~field[0];
                field[0] |= added;
                for (int j=0;j<3;++j) entry[j] += bit(added,j);
                q_left += blue(added);
            } else if (choice < 512) {
                const int u = choice-256;
                const int mask = (u<256-a ? 1 : 0) | (u<256-b ? 6 : 0);
                const int lost = mask & field[n-1];
                field[n-1] ^= lost;
                for (int j=0;j<3;++j) exit[j] += bit(lost,j);
                q_right -= red(lost);
            } else {
                for (int j=0;j<3;++j) killed[j] += bit(field[origin],j);
                field[origin] = 0;
            }
            ++special;
        }
        check(0<=q_left && q_left<=bound_left && 0<=q_right && q_right<=bound_right);
        if (t == next_scan || t==events) {
            next_scan += scan_interval;
            std::array<Count,3> observed{};
            Count obs_left=0, obs_right=0;
            bool saw_blue=false;
            for (int i=0; i<n; ++i) {
                const int w=field[i];
                check(w==0 || w==4 || w==6 || w==7);
                if (red(w)) check(!saw_blue);
                if (blue(w)) saw_blue=true;
                if (i<origin) obs_left+=blue(w);
                if (i>origin) obs_right+=red(w);
                for(int j=0;j<3;++j) observed[j]+=bit(w,j);
            }
            check(obs_left==q_left && obs_right==q_right);
            for(int j=0;j<3;++j)
                check(observed[j]==initial[j]+entry[j]-exit[j]-killed[j]);
            ++scans;
            if (checkpoints)
                *checkpoints<<t<<','<<scans<<','<<q_left<<','<<bound_left<<','
                            <<q_right<<','<<bound_right<<','
                            <<std::clock()/double(CLOCKS_PER_SEC)<<std::endl;
        }
        peak_left=std::max(peak_left,q_left);
        peak_right=std::max(peak_right,q_right);
        peak_bound_left=std::max(peak_bound_left,bound_left);
        peak_bound_right=std::max(peak_bound_right,bound_right);
    }
    std::cout<<cycle<<','<<row<<','<<seed<<','<<n<<','<<a<<','<<b<<','<<k<<','
      <<stop_event<<','<<special<<','<<scans<<','<<left_cross<<','<<right_cross<<','
      <<peak_left<<','<<peak_right<<','<<peak_bound_left<<','<<peak_bound_right<<','
      <<left[2]-left[0]<<','<<right[2]-right[0]<<','<<right[1]<<','
      <<std::clock()/double(CLOCKS_PER_SEC)<<std::endl;
}

int main(int argc, char **argv) {
    const double budget=argc>1 ? std::atof(argv[1]) : 1200;
    const int max_runs=argc>2 ? std::atoi(argv[2]) : 100000;
    std::cout<<"cycle,case,seed,sites,entry256,upper256,kill256,proposals,special,scans,"
      "left_disc_cross,right_disc_cross,peak_blue_left,peak_red_right,peak_bound_left,"
      "peak_bound_right,net_left,net_right,middle_transmitted,cpu_seconds"<<std::endl;
    if ((argc==3 || argc==4) && std::string(argv[1])=="large") {
        const Case large{262143,61,218,24,393216};
        std::ofstream checkpoints(argv[2],std::ios::app);
        check(bool(checkpoints));
        checkpoints<<"proposals,scan,blue_left,bound_left,red_right,bound_right,cpu_seconds"<<std::endl;
        const int stop_scan = argc == 4 ? std::atoi(argv[3]) : 0;
        check(stop_scan>=0 && stop_scan<=128);
        run(0,11,UINT64_C(270262143),large,&checkpoints,stop_scan);
        return 0;
    }
    for(int i=0;i<max_runs && std::clock()/double(CLOCKS_PER_SEC)<budget;++i) {
        int row=i%cases.size(), cycle=i/cases.size();
        run(cycle,row,UINT64_C(2783000)+i,cases.at(row));
    }
}
