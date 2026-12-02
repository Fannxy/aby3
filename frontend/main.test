#include <map>
#include <chrono>
#include <random>
#include <thread>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <mpi.h>
#include <tests_cryptoTools/UnitTests.h>

#include "aby3_tests/Test.h"
#include "aby3_tests/aby3_tests.h"
#include "eric.h"

#include "../aby3-Feddb-Core/feddb.h"
#include "../aby3-Feddb-Core/utils.h"
#include "../aby3-Feddb-Core/genperm.h"
#include "../aby3-RTR/BuildingBlocks.h"
#include "../aby3-RTR/debug.h"

using namespace oc;
using namespace aby3;

int main(int argc, char** argv) {
    oc::CLP cmd(argc, argv);


    int role = -1;
    if (cmd.isSet("role")) {
        auto keys = cmd.getMany<int>("role");
        role = keys[0];
    }
    if (role == -1) {
        throw std::runtime_error(LOCATION);
    }

    std::string timefile = "";
    if (cmd.isSet("timefile")) {
        auto tf = cmd.getMany<std::string>("timefile");
        timefile = tf[0];
    }

    std::cout << "start aby3: " << std::to_string(role) << std::endl;

    

    // setup communications.
    IOService ios;
    Sh3Encryptor enc;
    Sh3Evaluator eval;
    Sh3Runtime runtime;
    // distribute_setup((u64)role, ios, enc, eval, runtime);
    basic_setup((u64)role, ios, enc, eval, runtime);

    auto t_total_start = std::chrono::high_resolution_clock::now();

    feddb_reset_io_timing();

//create
    std::vector<i64Matrix> customer_0(2);
    i64Matrix customer_0_unit_size(1, 1);
    if (role == (1 - 1)%3 ){
        std::string path = "/root/plantest/benchmarks/tpch_test/8192/db/1/data/update/customer_0.csv" ;
        auto customer_0_csv_read_start = std::chrono::high_resolution_clock::now();
        std::ifstream file(path);
        if (!file.is_open()) {
            throw std::runtime_error("Failed to open file: " + path);
        }

        std::string customer_0_line;
        std::vector<std::vector<i64>> customer_0_data_rows;
        
        //read data from path
        while (std::getline(file, customer_0_line)) {
            if (customer_0_line.empty()) continue;
            
            std::vector<i64> row;
            std::istringstream iss(customer_0_line);
            std::string token;
            
            while (std::getline(iss, token, ',')) {
                if (!token.empty()) {
                    row.push_back(std::stoll(token));
                }
            }
            
            if (!row.empty()) {
                customer_0_data_rows.push_back(row);
            }
        }
        file.close();
        auto customer_0_csv_read_end = std::chrono::high_resolution_clock::now();
        feddb_add_io_time("create_csv_read",
            std::chrono::duration<double>(customer_0_csv_read_end - customer_0_csv_read_start).count());
        
        if (customer_0_data_rows.empty()) {
            throw std::runtime_error("No data found in file: " + path);
        }
        
        size_t customer_0_num_cols = customer_0_data_rows[0].size();
        size_t customer_0_num_rows = customer_0_data_rows.size();

        
        customer_0_unit_size(0, 0) = customer_0_num_rows ;
        large_data_sending(role, customer_0_unit_size, runtime, true);
        large_data_sending(role, customer_0_unit_size, runtime, false);
        
        for (size_t col = 0; col < customer_0_num_cols; col++) {
            customer_0[col].resize(customer_0_num_rows, 1); 
            for (size_t row = 0; row < customer_0_num_rows; row++) {
                customer_0[col](row, 0) = customer_0_data_rows[row][col];
            }
        }
        
    }
    else if(role == (1)%3){
        large_data_receiving(role, customer_0_unit_size, runtime, true);
    }
    else if(role == (1 + 1)%3){
        large_data_receiving(role, customer_0_unit_size, runtime, false);
    }
    
//close
    std::vector<i64Matrix> customer_close_to_joined_1_plain_cols;
    std::vector<si64Matrix> customer_close_to_joined_1_cipher_cols;

    std::vector<int> customer_close_to_joined_1_plain_cols_idx = {};
    std::vector<int> customer_close_to_joined_1_cipher_cols_idx = {0, 1};

    // 合并 plain 列通信：先 pack 成一个大矩阵，一次通信，再 unpack 回各列
    if (!customer_close_to_joined_1_plain_cols_idx.empty()) {
        size_t customer_close_to_joined_1_plain_cols_rows = customer_0_unit_size(0, 0);
        size_t customer_close_to_joined_1_plain_cols_count = customer_close_to_joined_1_plain_cols_idx.size();
        i64Matrix customer_close_to_joined_1_plain_cols_merged(customer_close_to_joined_1_plain_cols_count *  customer_close_to_joined_1_plain_cols_rows, 1);

        if (role == (1 - 1) % 3) {
            for (u64 i = 0; i < customer_close_to_joined_1_plain_cols_count; ++i) {
                const auto &idx = customer_close_to_joined_1_plain_cols_idx[i];
                std::memcpy(
                    customer_close_to_joined_1_plain_cols_merged.data() + i * customer_close_to_joined_1_plain_cols_rows,
                    customer_0[idx].data(),
                    customer_close_to_joined_1_plain_cols_rows * sizeof(customer_0[idx](0, 0)));
            }
        }

        if (role == (1 - 1) % 3) {
            large_data_sending(role, customer_close_to_joined_1_plain_cols_merged, runtime, true);
            large_data_sending(role, customer_close_to_joined_1_plain_cols_merged, runtime, false);
        } else if (role == (1) % 3) {
            customer_close_to_joined_1_plain_cols_merged.resize(customer_close_to_joined_1_plain_cols_count * customer_0_unit_size(0, 0), 1);
            large_data_receiving(role, customer_close_to_joined_1_plain_cols_merged, runtime, true);
        } else if (role == (1 + 1) % 3) {
            customer_close_to_joined_1_plain_cols_merged.resize(customer_close_to_joined_1_plain_cols_count * customer_0_unit_size(0, 0), 1);
            large_data_receiving(role, customer_close_to_joined_1_plain_cols_merged, runtime, false);
        }

        for (u64 i = 0; i < customer_close_to_joined_1_plain_cols_count; ++i) {
            i64Matrix customer_close_to_joined_1_plain_col(customer_close_to_joined_1_plain_cols_rows, 1);
            std::memcpy(
                customer_close_to_joined_1_plain_col.data(),
                customer_close_to_joined_1_plain_cols_merged.data() + i * customer_close_to_joined_1_plain_cols_rows,
                customer_close_to_joined_1_plain_cols_rows * sizeof(customer_close_to_joined_1_plain_cols_merged(0, 0)));
            customer_close_to_joined_1_plain_cols.push_back(customer_close_to_joined_1_plain_col);
        }
    }
    //只有有数据的那个role会有customer_0[idx]的数据，其他的只会有customer_close_to_joined_1_plain_cols

    /*
    //合在一起
    for(const auto &idx : customer_close_to_joined_1_plain_cols_idx){
        if(role == (1 - 1)%3){
            large_data_sending(role, customer_0[idx], runtime, true);
            large_data_sending(role, customer_0[idx], runtime, false);
        }
        else if(role == (1)%3){
            customer_0[idx].resize(customer_0_unit_size(0, 0), 1);
            large_data_receiving(role, customer_0[idx], runtime, true);
        }
        else if(role == (1 + 1)%3){
            customer_0[idx].resize(customer_0_unit_size(0, 0), 1);
            large_data_receiving(role, customer_0[idx], runtime, false);
        }
        customer_close_to_joined_1_plain_cols.push_back(customer_0[idx]);
    }
    */


    // 合并 cipher 列加密：先 pack 成一个大矩阵，一次 local/remote，再 unpack 回各列
    if (!customer_close_to_joined_1_cipher_cols_idx.empty()) {
        size_t customer_close_to_joined_1_cipher_cols_rows = customer_0_unit_size(0, 0);
        size_t customer_close_to_joined_1_cipher_cols_count = customer_close_to_joined_1_cipher_cols_idx.size();

        i64Matrix customer_close_to_joined_1_cipher_plain_merged(customer_close_to_joined_1_cipher_cols_count * customer_close_to_joined_1_cipher_cols_rows, 1);
        si64Matrix customer_close_to_joined_1_cipher_merged(customer_close_to_joined_1_cipher_cols_count * customer_close_to_joined_1_cipher_cols_rows, 1);

        if (role == (1 - 1) % 3) {
            for (u64 i = 0; i < customer_close_to_joined_1_cipher_cols_count; ++i) {
                const auto &idx = customer_close_to_joined_1_cipher_cols_idx[i];
                std::memcpy(
                    customer_close_to_joined_1_cipher_plain_merged.data() + i * customer_close_to_joined_1_cipher_cols_rows,
                    customer_0[idx].data(),
                    customer_close_to_joined_1_cipher_cols_rows * sizeof(customer_0[idx](0, 0)));
            }
            enc.localIntMatrix(runtime, customer_close_to_joined_1_cipher_plain_merged, customer_close_to_joined_1_cipher_merged).get();
        } else {
            enc.remoteIntMatrix(runtime, customer_close_to_joined_1_cipher_merged).get();
        }

        for (u64 i = 0; i < customer_close_to_joined_1_cipher_cols_count; ++i) {
            si64Matrix customer_close_to_joined_1_i(customer_close_to_joined_1_cipher_cols_rows, 1);
            std::memcpy(
                customer_close_to_joined_1_i.mShares[0].data(),
                customer_close_to_joined_1_cipher_merged.mShares[0].data() + i * customer_close_to_joined_1_cipher_cols_rows,
                customer_close_to_joined_1_cipher_cols_rows * sizeof(customer_close_to_joined_1_cipher_merged.mShares[0](0, 0)));
            std::memcpy(
                customer_close_to_joined_1_i.mShares[1].data(),
                customer_close_to_joined_1_cipher_merged.mShares[1].data() + i * customer_close_to_joined_1_cipher_cols_rows,
                customer_close_to_joined_1_cipher_cols_rows * sizeof(customer_close_to_joined_1_cipher_merged.mShares[1](0, 0)));
            customer_close_to_joined_1_cipher_cols.push_back(customer_close_to_joined_1_i);
        }
    }

    /*
    for (const auto &idx : customer_close_to_joined_1_cipher_cols_idx){
        si64Matrix customer_close_to_joined_1_i(customer_0_unit_size(0, 0), 1);
        if (role == (1 - 1)%3){
            enc.localIntMatrix(runtime, customer_0[idx], customer_close_to_joined_1_i).get();
        } else {
            enc.remoteIntMatrix(runtime, customer_close_to_joined_1_i).get();
        }
        customer_close_to_joined_1_cipher_cols.push_back(customer_close_to_joined_1_i);
    }
    */

//create
    std::vector<i64Matrix> orders_2(3);
    i64Matrix orders_2_unit_size(1, 1);
    if (role == (2 - 1)%3 ){
        std::string path = "/root/plantest/benchmarks/tpch_test/8192/db/2/data/update/orders_2.csv" ;
        auto orders_2_csv_read_start = std::chrono::high_resolution_clock::now();
        std::ifstream file(path);
        if (!file.is_open()) {
            throw std::runtime_error("Failed to open file: " + path);
        }

        std::string orders_2_line;
        std::vector<std::vector<i64>> orders_2_data_rows;
        
        //read data from path
        while (std::getline(file, orders_2_line)) {
            if (orders_2_line.empty()) continue;
            
            std::vector<i64> row;
            std::istringstream iss(orders_2_line);
            std::string token;
            
            while (std::getline(iss, token, ',')) {
                if (!token.empty()) {
                    row.push_back(std::stoll(token));
                }
            }
            
            if (!row.empty()) {
                orders_2_data_rows.push_back(row);
            }
        }
        file.close();
        auto orders_2_csv_read_end = std::chrono::high_resolution_clock::now();
        feddb_add_io_time("create_csv_read",
            std::chrono::duration<double>(orders_2_csv_read_end - orders_2_csv_read_start).count());
        
        if (orders_2_data_rows.empty()) {
            throw std::runtime_error("No data found in file: " + path);
        }
        
        size_t orders_2_num_cols = orders_2_data_rows[0].size();
        size_t orders_2_num_rows = orders_2_data_rows.size();

        
        orders_2_unit_size(0, 0) = orders_2_num_rows ;
        large_data_sending(role, orders_2_unit_size, runtime, true);
        large_data_sending(role, orders_2_unit_size, runtime, false);
        
        for (size_t col = 0; col < orders_2_num_cols; col++) {
            orders_2[col].resize(orders_2_num_rows, 1); 
            for (size_t row = 0; row < orders_2_num_rows; row++) {
                orders_2[col](row, 0) = orders_2_data_rows[row][col];
            }
        }
        
    }
    else if(role == (2)%3){
        large_data_receiving(role, orders_2_unit_size, runtime, true);
    }
    else if(role == (2 + 1)%3){
        large_data_receiving(role, orders_2_unit_size, runtime, false);
    }
    
//close
    std::vector<i64Matrix> orders_close_to_joined_3_plain_cols;
    std::vector<si64Matrix> orders_close_to_joined_3_cipher_cols;

    std::vector<int> orders_close_to_joined_3_plain_cols_idx = {};
    std::vector<int> orders_close_to_joined_3_cipher_cols_idx = {0, 1, 2};

    // 合并 plain 列通信：先 pack 成一个大矩阵，一次通信，再 unpack 回各列
    if (!orders_close_to_joined_3_plain_cols_idx.empty()) {
        size_t orders_close_to_joined_3_plain_cols_rows = orders_2_unit_size(0, 0);
        size_t orders_close_to_joined_3_plain_cols_count = orders_close_to_joined_3_plain_cols_idx.size();
        i64Matrix orders_close_to_joined_3_plain_cols_merged(orders_close_to_joined_3_plain_cols_count *  orders_close_to_joined_3_plain_cols_rows, 1);

        if (role == (2 - 1) % 3) {
            for (u64 i = 0; i < orders_close_to_joined_3_plain_cols_count; ++i) {
                const auto &idx = orders_close_to_joined_3_plain_cols_idx[i];
                std::memcpy(
                    orders_close_to_joined_3_plain_cols_merged.data() + i * orders_close_to_joined_3_plain_cols_rows,
                    orders_2[idx].data(),
                    orders_close_to_joined_3_plain_cols_rows * sizeof(orders_2[idx](0, 0)));
            }
        }

        if (role == (2 - 1) % 3) {
            large_data_sending(role, orders_close_to_joined_3_plain_cols_merged, runtime, true);
            large_data_sending(role, orders_close_to_joined_3_plain_cols_merged, runtime, false);
        } else if (role == (2) % 3) {
            orders_close_to_joined_3_plain_cols_merged.resize(orders_close_to_joined_3_plain_cols_count * orders_2_unit_size(0, 0), 1);
            large_data_receiving(role, orders_close_to_joined_3_plain_cols_merged, runtime, true);
        } else if (role == (2 + 1) % 3) {
            orders_close_to_joined_3_plain_cols_merged.resize(orders_close_to_joined_3_plain_cols_count * orders_2_unit_size(0, 0), 1);
            large_data_receiving(role, orders_close_to_joined_3_plain_cols_merged, runtime, false);
        }

        for (u64 i = 0; i < orders_close_to_joined_3_plain_cols_count; ++i) {
            i64Matrix orders_close_to_joined_3_plain_col(orders_close_to_joined_3_plain_cols_rows, 1);
            std::memcpy(
                orders_close_to_joined_3_plain_col.data(),
                orders_close_to_joined_3_plain_cols_merged.data() + i * orders_close_to_joined_3_plain_cols_rows,
                orders_close_to_joined_3_plain_cols_rows * sizeof(orders_close_to_joined_3_plain_cols_merged(0, 0)));
            orders_close_to_joined_3_plain_cols.push_back(orders_close_to_joined_3_plain_col);
        }
    }
    //只有有数据的那个role会有orders_2[idx]的数据，其他的只会有orders_close_to_joined_3_plain_cols

    /*
    //合在一起
    for(const auto &idx : orders_close_to_joined_3_plain_cols_idx){
        if(role == (2 - 1)%3){
            large_data_sending(role, orders_2[idx], runtime, true);
            large_data_sending(role, orders_2[idx], runtime, false);
        }
        else if(role == (2)%3){
            orders_2[idx].resize(orders_2_unit_size(0, 0), 1);
            large_data_receiving(role, orders_2[idx], runtime, true);
        }
        else if(role == (2 + 1)%3){
            orders_2[idx].resize(orders_2_unit_size(0, 0), 1);
            large_data_receiving(role, orders_2[idx], runtime, false);
        }
        orders_close_to_joined_3_plain_cols.push_back(orders_2[idx]);
    }
    */


    // 合并 cipher 列加密：先 pack 成一个大矩阵，一次 local/remote，再 unpack 回各列
    if (!orders_close_to_joined_3_cipher_cols_idx.empty()) {
        size_t orders_close_to_joined_3_cipher_cols_rows = orders_2_unit_size(0, 0);
        size_t orders_close_to_joined_3_cipher_cols_count = orders_close_to_joined_3_cipher_cols_idx.size();

        i64Matrix orders_close_to_joined_3_cipher_plain_merged(orders_close_to_joined_3_cipher_cols_count * orders_close_to_joined_3_cipher_cols_rows, 1);
        si64Matrix orders_close_to_joined_3_cipher_merged(orders_close_to_joined_3_cipher_cols_count * orders_close_to_joined_3_cipher_cols_rows, 1);

        if (role == (2 - 1) % 3) {
            for (u64 i = 0; i < orders_close_to_joined_3_cipher_cols_count; ++i) {
                const auto &idx = orders_close_to_joined_3_cipher_cols_idx[i];
                std::memcpy(
                    orders_close_to_joined_3_cipher_plain_merged.data() + i * orders_close_to_joined_3_cipher_cols_rows,
                    orders_2[idx].data(),
                    orders_close_to_joined_3_cipher_cols_rows * sizeof(orders_2[idx](0, 0)));
            }
            enc.localIntMatrix(runtime, orders_close_to_joined_3_cipher_plain_merged, orders_close_to_joined_3_cipher_merged).get();
        } else {
            enc.remoteIntMatrix(runtime, orders_close_to_joined_3_cipher_merged).get();
        }

        for (u64 i = 0; i < orders_close_to_joined_3_cipher_cols_count; ++i) {
            si64Matrix orders_close_to_joined_3_i(orders_close_to_joined_3_cipher_cols_rows, 1);
            std::memcpy(
                orders_close_to_joined_3_i.mShares[0].data(),
                orders_close_to_joined_3_cipher_merged.mShares[0].data() + i * orders_close_to_joined_3_cipher_cols_rows,
                orders_close_to_joined_3_cipher_cols_rows * sizeof(orders_close_to_joined_3_cipher_merged.mShares[0](0, 0)));
            std::memcpy(
                orders_close_to_joined_3_i.mShares[1].data(),
                orders_close_to_joined_3_cipher_merged.mShares[1].data() + i * orders_close_to_joined_3_cipher_cols_rows,
                orders_close_to_joined_3_cipher_cols_rows * sizeof(orders_close_to_joined_3_cipher_merged.mShares[1](0, 0)));
            orders_close_to_joined_3_cipher_cols.push_back(orders_close_to_joined_3_i);
        }
    }

    /*
    for (const auto &idx : orders_close_to_joined_3_cipher_cols_idx){
        si64Matrix orders_close_to_joined_3_i(orders_2_unit_size(0, 0), 1);
        if (role == (2 - 1)%3){
            enc.localIntMatrix(runtime, orders_2[idx], orders_close_to_joined_3_i).get();
        } else {
            enc.remoteIntMatrix(runtime, orders_close_to_joined_3_i).get();
        }
        orders_close_to_joined_3_cipher_cols.push_back(orders_close_to_joined_3_i);
    }
    */

//join

   //left/right_rel to all_cipher
   std::vector<si64Matrix> customer_close_to_joined_1;
   both2cipher(role, customer_close_to_joined_1_plain_cols_idx, customer_close_to_joined_1_cipher_cols_idx, customer_close_to_joined_1_plain_cols, customer_close_to_joined_1_cipher_cols
               , customer_close_to_joined_1, enc, eval, runtime);
   std::vector<si64Matrix> orders_close_to_joined_3;
   both2cipher(role, orders_close_to_joined_3_plain_cols_idx, orders_close_to_joined_3_cipher_cols_idx, orders_close_to_joined_3_plain_cols, orders_close_to_joined_3_cipher_cols
               , orders_close_to_joined_3, enc, eval, runtime);


   //other_idxs
   std::vector<int> customer_close_to_joined_1_join_idxs = {0} ;
   std::vector<int> orders_close_to_joined_3_join_idxs = {0} ;
   std::vector<int> customer_close_to_joined_1_other_idxs, orders_close_to_joined_3_other_idxs;

   if(customer_close_to_joined_1_join_idxs.size() != orders_close_to_joined_3_join_idxs.size()){
      throw std::runtime_error("join key_cols is not consistent") ;
   }

   for(size_t i = 0; i < customer_close_to_joined_1.size(); i++){
      if (std::find(customer_close_to_joined_1_join_idxs.begin(),
                    customer_close_to_joined_1_join_idxs.end(),
                    static_cast<int>(i)) == customer_close_to_joined_1_join_idxs.end()) {
         customer_close_to_joined_1_other_idxs.push_back(static_cast<int>(i));
      }
   }

   for(size_t i = 0; i < orders_close_to_joined_3.size(); i++){
      if (std::find(orders_close_to_joined_3_join_idxs.begin(),
                    orders_close_to_joined_3_join_idxs.end(),
                    static_cast<int>(i)) == orders_close_to_joined_3_join_idxs.end()) {
         orders_close_to_joined_3_other_idxs.push_back(static_cast<int>(i));
      }
   }

   //分别得到两方的key和other列
   std::vector<si64Matrix> customer_close_to_joined_1_key, customer_close_to_joined_1_other;
   std::vector<si64Matrix> orders_close_to_joined_3_key, orders_close_to_joined_3_other;
   for(size_t i = 0; i < customer_close_to_joined_1_join_idxs.size(); i++){
      customer_close_to_joined_1_key.push_back(customer_close_to_joined_1[customer_close_to_joined_1_join_idxs[i]]);
   }
   for(size_t i = 0; i < customer_close_to_joined_1_other_idxs.size(); i++){
      customer_close_to_joined_1_other.push_back(customer_close_to_joined_1[customer_close_to_joined_1_other_idxs[i]]);
   }
   for(size_t i = 0; i < orders_close_to_joined_3_join_idxs.size(); i++){
      orders_close_to_joined_3_key.push_back(orders_close_to_joined_3[orders_close_to_joined_3_join_idxs[i]]);
   }
   for(size_t i = 0; i < orders_close_to_joined_3_other_idxs.size(); i++){
      orders_close_to_joined_3_other.push_back(orders_close_to_joined_3[orders_close_to_joined_3_other_idxs[i]]);
   }

   //join
   std::vector<i64Matrix> joined_4_plain_cols = {};
   std::vector<si64Matrix> joined_4_cipher_cols ;

   join(role, customer_close_to_joined_1_key, customer_close_to_joined_1_other, 
      orders_close_to_joined_3_key, orders_close_to_joined_3_other,
      joined_4_cipher_cols, enc, eval, runtime);


   int joined_4_size = customer_close_to_joined_1_join_idxs.size() + customer_close_to_joined_1_other_idxs.size() + orders_close_to_joined_3_other_idxs.size() ;
   std::vector<int> joined_4_plain_cols_idx = {} ;
   std::vector<int> joined_4_cipher_cols_idx(joined_4_size);
   for(size_t i = 0; i < joined_4_size; i++){
      joined_4_cipher_cols_idx[i] = i ;
   }

  //filter(全转成密文的版本)
    std::vector<si64Matrix> joined_4;
    both2cipher(role, joined_4_plain_cols_idx, joined_4_cipher_cols_idx, joined_4_plain_cols, joined_4_cipher_cols
        , joined_4, enc, eval, runtime);


    std::vector<i64Matrix> joined_filtered_5_plain_cols = {};
    std::vector<si64Matrix> joined_filtered_5_cipher_cols;
    std::vector<int> joined_filtered_5_plain_cols_idx = {} ;
    std::vector<int> joined_filtered_5_cipher_cols_idx;

    //就把3和{{{OTHER_COL}}}写成一个就好
    //bool joined_filtered_5_is_scalar = true ; 
    filter(role, joined_4, 3, 3, 
        true, "=", joined_filtered_5_cipher_cols,
        enc, eval, runtime);

    
    //输出必然是全密文的
    for(size_t i = 0; i <  joined_filtered_5_cipher_cols.size() ; i++){
        joined_filtered_5_cipher_cols_idx.push_back(i);
    }

    //agg_count
    //input所有列先全部转成密文
    std::vector<si64Matrix> joined_filtered_5;
    both2cipher(role, joined_filtered_5_plain_cols_idx, joined_filtered_5_cipher_cols_idx, joined_filtered_5_plain_cols, joined_filtered_5_cipher_cols
                , joined_filtered_5, enc, eval, runtime);


    std::vector<int> joined_filtered_5_group_idxs = {0} ;
    
    std::vector<si64Matrix> joined_filtered_5_group_cols;
    std::vector<si64Matrix> grouped_c_count_joined_filtered_6_group_cols;
    si64Matrix grouped_c_count_joined_filtered_6_cnt_col;

    for(size_t i = 0; i < joined_filtered_5_group_idxs.size(); i++){
        joined_filtered_5_group_cols.push_back(joined_filtered_5[joined_filtered_5_group_idxs[i]]);
    }
    group_count(role, joined_filtered_5_group_cols, grouped_c_count_joined_filtered_6_group_cols,
                    grouped_c_count_joined_filtered_6_cnt_col, enc, eval, runtime);

    
    std::vector<i64Matrix> grouped_c_count_joined_filtered_6_plain_cols = {};
    std::vector<si64Matrix> grouped_c_count_joined_filtered_6_cipher_cols ;
    grouped_c_count_joined_filtered_6_cipher_cols = grouped_c_count_joined_filtered_6_group_cols;
    grouped_c_count_joined_filtered_6_cipher_cols.push_back(grouped_c_count_joined_filtered_6_cnt_col);

    std::vector<int> grouped_c_count_joined_filtered_6_plain_cols_idx = {} ;
    std::vector<int> grouped_c_count_joined_filtered_6_cipher_cols_idx;
    for(size_t i = 0; i < grouped_c_count_joined_filtered_6_cipher_cols.size(); i++){
        grouped_c_count_joined_filtered_6_cipher_cols_idx.push_back(i);
    }


   


//project

    std::map<int, int> c_orders_7_select_map = {{0, 0}, {1, 1}} ;

    std::vector<int> grouped_c_count_joined_filtered_6_select_idx;
    for(const auto &pair : c_orders_7_select_map){
        grouped_c_count_joined_filtered_6_select_idx.push_back(pair.first);
    }
    std::vector<int> grouped_c_count_joined_filtered_6_plain_select_idx ;
    std::vector<int> grouped_c_count_joined_filtered_6_cipher_select_idx ;

    std::vector<si64Matrix> c_orders_7_cipher_cols;
    std::vector<i64Matrix> c_orders_7_plain_cols ;

    //select_idx : plain / cipher
    for(size_t i = 0 ; i < grouped_c_count_joined_filtered_6_plain_cols_idx.size() ; i++){
        if(std::find(grouped_c_count_joined_filtered_6_select_idx.begin(), grouped_c_count_joined_filtered_6_select_idx.end(), grouped_c_count_joined_filtered_6_plain_cols_idx[i]) != grouped_c_count_joined_filtered_6_select_idx.end()){
            grouped_c_count_joined_filtered_6_plain_select_idx.push_back(grouped_c_count_joined_filtered_6_plain_cols_idx[i]);
            c_orders_7_plain_cols.push_back(grouped_c_count_joined_filtered_6_plain_cols[i]);
        }
    }

    for(size_t i = 0 ; i < grouped_c_count_joined_filtered_6_cipher_cols_idx.size() ; i++){
        if(std::find(grouped_c_count_joined_filtered_6_select_idx.begin(), grouped_c_count_joined_filtered_6_select_idx.end(), grouped_c_count_joined_filtered_6_cipher_cols_idx[i]) != grouped_c_count_joined_filtered_6_select_idx.end()){
            grouped_c_count_joined_filtered_6_cipher_select_idx.push_back(grouped_c_count_joined_filtered_6_cipher_cols_idx[i]);
            c_orders_7_cipher_cols.push_back(grouped_c_count_joined_filtered_6_cipher_cols[i]);
        }
    }
    

    std::vector<int> c_orders_7_plain_cols_idx;
    std::vector<int> c_orders_7_cipher_cols_idx;
    for(const auto &idx : grouped_c_count_joined_filtered_6_plain_select_idx){
        c_orders_7_plain_cols_idx.push_back(c_orders_7_select_map[idx]);
    }

    for(const auto &idx : grouped_c_count_joined_filtered_6_cipher_select_idx){
        c_orders_7_cipher_cols_idx.push_back(c_orders_7_select_map[idx]);
    }
    



//project

    std::map<int, int> c_orders_projected_8_select_map = {{1, 0}} ;

    std::vector<int> c_orders_7_select_idx;
    for(const auto &pair : c_orders_projected_8_select_map){
        c_orders_7_select_idx.push_back(pair.first);
    }
    std::vector<int> c_orders_7_plain_select_idx ;
    std::vector<int> c_orders_7_cipher_select_idx ;

    std::vector<si64Matrix> c_orders_projected_8_cipher_cols;
    std::vector<i64Matrix> c_orders_projected_8_plain_cols ;

    //select_idx : plain / cipher
    for(size_t i = 0 ; i < c_orders_7_plain_cols_idx.size() ; i++){
        if(std::find(c_orders_7_select_idx.begin(), c_orders_7_select_idx.end(), c_orders_7_plain_cols_idx[i]) != c_orders_7_select_idx.end()){
            c_orders_7_plain_select_idx.push_back(c_orders_7_plain_cols_idx[i]);
            c_orders_projected_8_plain_cols.push_back(c_orders_7_plain_cols[i]);
        }
    }

    for(size_t i = 0 ; i < c_orders_7_cipher_cols_idx.size() ; i++){
        if(std::find(c_orders_7_select_idx.begin(), c_orders_7_select_idx.end(), c_orders_7_cipher_cols_idx[i]) != c_orders_7_select_idx.end()){
            c_orders_7_cipher_select_idx.push_back(c_orders_7_cipher_cols_idx[i]);
            c_orders_projected_8_cipher_cols.push_back(c_orders_7_cipher_cols[i]);
        }
    }
    

    std::vector<int> c_orders_projected_8_plain_cols_idx;
    std::vector<int> c_orders_projected_8_cipher_cols_idx;
    for(const auto &idx : c_orders_7_plain_select_idx){
        c_orders_projected_8_plain_cols_idx.push_back(c_orders_projected_8_select_map[idx]);
    }

    for(const auto &idx : c_orders_7_cipher_select_idx){
        c_orders_projected_8_cipher_cols_idx.push_back(c_orders_projected_8_select_map[idx]);
    }
    



//open
    if(role == (1) % 3){
        size_t c_orders_projected_open_9_cipher_cols_count = c_orders_projected_8_cipher_cols.size();
        if (c_orders_projected_open_9_cipher_cols_count > 0) {
            size_t c_orders_projected_open_9_cipher_cols_rows = c_orders_projected_8_cipher_cols[0].rows();
            size_t c_orders_projected_open_9_cipher_merge_rows = c_orders_projected_open_9_cipher_cols_count * c_orders_projected_open_9_cipher_cols_rows;
            si64Matrix c_orders_projected_8_cipher_cols_merge(c_orders_projected_open_9_cipher_merge_rows, 1);
            for(size_t i = 0; i < c_orders_projected_open_9_cipher_cols_count; i++){
                std::memcpy(
                    c_orders_projected_8_cipher_cols_merge.mShares[0].data() + i * c_orders_projected_open_9_cipher_cols_rows,
                    c_orders_projected_8_cipher_cols[i].mShares[0].data(),
                    c_orders_projected_open_9_cipher_cols_rows * sizeof(c_orders_projected_8_cipher_cols[i].mShares[0](0, 0)));
                std::memcpy(
                    c_orders_projected_8_cipher_cols_merge.mShares[1].data() + i * c_orders_projected_open_9_cipher_cols_rows,
                    c_orders_projected_8_cipher_cols[i].mShares[1].data(),
                    c_orders_projected_open_9_cipher_cols_rows * sizeof(c_orders_projected_8_cipher_cols[i].mShares[1](0, 0)));
            }
            large_data_sending(role, c_orders_projected_8_cipher_cols_merge.mShares[0], runtime, false);
        }

        /*
        for(size_t i = 0; i < c_orders_projected_8_cipher_cols.size(); i++){
            large_data_sending(role, c_orders_projected_8_cipher_cols[i].mShares[0], runtime, false);
        }
        */
    }
    else if(role ==(1 - 1)%3){
        //将cipher_cols恢复成明文（合并通信后再拆分）
        size_t c_orders_projected_open_9_cipher_cols_count = c_orders_projected_8_cipher_cols.size();
        std::vector<i64Matrix> c_orders_projected_open_9_cipher_cols(c_orders_projected_open_9_cipher_cols_count);
        if (c_orders_projected_open_9_cipher_cols_count > 0) {
            size_t c_orders_projected_open_9_cipher_cols_rows = c_orders_projected_8_cipher_cols[0].rows();
            size_t c_orders_projected_open_9_cipher_merge_rows = c_orders_projected_open_9_cipher_cols_count * c_orders_projected_open_9_cipher_cols_rows;

            si64Matrix c_orders_projected_8_cipher_cols_merge(c_orders_projected_open_9_cipher_merge_rows, 1);
            for(size_t i = 0; i < c_orders_projected_open_9_cipher_cols_count; i++){
                std::memcpy(
                    c_orders_projected_8_cipher_cols_merge.mShares[0].data() + i * c_orders_projected_open_9_cipher_cols_rows,
                    c_orders_projected_8_cipher_cols[i].mShares[0].data(),
                    c_orders_projected_open_9_cipher_cols_rows * sizeof(c_orders_projected_8_cipher_cols[i].mShares[0](0, 0)));
                std::memcpy(
                    c_orders_projected_8_cipher_cols_merge.mShares[1].data() + i * c_orders_projected_open_9_cipher_cols_rows,
                    c_orders_projected_8_cipher_cols[i].mShares[1].data(),
                    c_orders_projected_open_9_cipher_cols_rows * sizeof(c_orders_projected_8_cipher_cols[i].mShares[1](0, 0)));
            }

            i64Matrix c_orders_projected_open_9_cipher_cols_recv_merge(c_orders_projected_open_9_cipher_merge_rows, 1);
            large_data_receiving(role, c_orders_projected_open_9_cipher_cols_recv_merge, runtime, false);
            i64Matrix c_orders_projected_open_9_cipher_cols_merge = c_orders_projected_open_9_cipher_cols_recv_merge;
            c_orders_projected_open_9_cipher_cols_merge += c_orders_projected_8_cipher_cols_merge.mShares[0];
            c_orders_projected_open_9_cipher_cols_merge += c_orders_projected_8_cipher_cols_merge.mShares[1];

            for(size_t i = 0; i < c_orders_projected_open_9_cipher_cols_count; i++){
                c_orders_projected_open_9_cipher_cols[i].resize(c_orders_projected_open_9_cipher_cols_rows, 1);
                std::memcpy(
                    c_orders_projected_open_9_cipher_cols[i].data(),
                    c_orders_projected_open_9_cipher_cols_merge.data() + i * c_orders_projected_open_9_cipher_cols_rows,
                    c_orders_projected_open_9_cipher_cols_rows * sizeof(c_orders_projected_open_9_cipher_cols_merge(0, 0)));
            }
        }

        /*
        for(size_t i = 0; i < c_orders_projected_open_9_cipher_cols.size(); i++){
            c_orders_projected_open_9_cipher_cols[i].resize(c_orders_projected_8_cipher_cols[i].rows(), 1);
            large_data_receiving(role, c_orders_projected_open_9_cipher_cols[i], runtime, false);
            c_orders_projected_open_9_cipher_cols[i] += c_orders_projected_8_cipher_cols[i].mShares[0];
            c_orders_projected_open_9_cipher_cols[i] += c_orders_projected_8_cipher_cols[i].mShares[1];
        }
        */

        //全明文c_orders_projected_open_9
        size_t c_orders_projected_open_9_size = c_orders_projected_8_plain_cols.size() + c_orders_projected_8_cipher_cols.size();
        std::vector<i64Matrix> c_orders_projected_open_9(c_orders_projected_open_9_size);

        //直接加入明文列
        for(size_t i=0 ; i < c_orders_projected_8_plain_cols.size() ; i++){
            c_orders_projected_open_9[c_orders_projected_8_plain_cols_idx[i]] = c_orders_projected_8_plain_cols[i];
        }
        //加入恢复的密文列
        for(size_t i=0 ; i < c_orders_projected_8_cipher_cols.size() ; i++){
            c_orders_projected_open_9[c_orders_projected_8_cipher_cols_idx[i]] = c_orders_projected_open_9_cipher_cols[i];
        }
        

        //存储在STP下的i64Matrix
        auto c_orders_projected_open_9_csv_write_start = std::chrono::high_resolution_clock::now();
        std::ofstream file("/root/plantest/benchmarks/tpch_test/8192/db/1/data/update/c_orders_projected_open_9.csv");
        if (!file.is_open()) {
            throw std::runtime_error("Failed to open file: ");
        }
        for(size_t j = 0; j < c_orders_projected_open_9[0].rows(); j++) {
            for(size_t i = 0; i < c_orders_projected_open_9.size(); i++) {
                file << c_orders_projected_open_9[i](j,0) ;
                if(i < c_orders_projected_open_9.size()-1){
                    file << "," ;
                }
            }
            file << std::endl;
        }
        file.close();
        auto c_orders_projected_open_9_csv_write_end = std::chrono::high_resolution_clock::now();
        feddb_add_io_time("open_csv_write",
            std::chrono::duration<double>(c_orders_projected_open_9_csv_write_end - c_orders_projected_open_9_csv_write_start).count());

    }



    auto t_total_end = std::chrono::high_resolution_clock::now();
    double run_time = std::chrono::duration<double>(t_total_end - t_total_start).count();

    std::cout << "done aby3: " << std::to_string(role) << std::endl;

    feddb_write_io_timing_snapshot(role);
    feddb_write_run_time_snapshot(role, run_time);

    if (role == 0 && !timefile.empty()) {
        double compute_time = feddb_aggregate_max_compute_time();
        std::ofstream ofs(timefile);
        if (ofs.is_open()) {
            ofs << std::fixed << std::setprecision(6);
            ofs << "Compute Time: " << compute_time << " s" << std::endl;
            feddb_write_per_role_compute_timing_to_stream(ofs);
            ofs.close();
        }
    }

    return 0;
}