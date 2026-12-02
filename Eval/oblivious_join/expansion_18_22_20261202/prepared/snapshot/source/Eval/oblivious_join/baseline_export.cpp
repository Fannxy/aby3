// Reproduce the first batch's exact C++ mt19937_64/std::shuffle input order.
// Adding a payload uses an independent RNG, after both original shuffles.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc,char** argv) {
    try {
        if(argc!=3) throw std::runtime_error("Usage: baseline_export CASES.csv EXISTING_OUTPUT_DIR");
        std::ifstream cases(argv[1]); std::string line;
        if(!std::getline(cases,line) || line!="case_id,split,n1,n2,domain,match_keys,seed")
            throw std::runtime_error("Invalid baseline CSV header");
        while(std::getline(cases,line)) {
            if(line.empty())continue;
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line); std::string id,split;
            size_t nl,nr,domain,matches; uint64_t seed;
            if(!(row>>id>>split>>nl>>nr>>domain>>matches>>seed) || !domain || matches>domain)
                throw std::runtime_error("Invalid baseline case");
            std::vector<int64_t> left(nl),right(nr);
            std::mt19937_64 rng(seed);
            for(size_t i=0;i<nl;++i)left[i]=i%domain+1;
            for(size_t i=0;i<nr;++i) {
                size_t bucket=i%domain;
                right[i]=bucket<matches ? bucket+1 : domain+bucket+1;
            }
            std::shuffle(left.begin(),left.end(),rng);
            std::shuffle(right.begin(),right.end(),rng);
            const std::string base=std::string(argv[2])+"/"+id+"/";
            std::ofstream l(base+"customer.csv"),r11(base+"orders_11.csv"),r12(base+"orders_12.csv");
            if(!l || !r11 || !r12)throw std::runtime_error("Output directory missing");
            std::mt19937_64 extra(seed ^ UINT64_C(0x9e3779b97f4a7c15));
            for(size_t i=0;i<nl;++i)l<<left[i]<<','<<i+1<<'\n';
            for(size_t i=0;i<nr;++i) {
                r11<<right[i]<<','<<i+1<<'\n';
                r12<<right[i]<<','<<i+1<<','<<1+extra()%5<<'\n';
            }
            l.close();r11.close();r12.close();
            if(!l || !r11 || !r12)throw std::runtime_error("Writing CSV failed");
            std::cout<<id<<" exported\n";
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
