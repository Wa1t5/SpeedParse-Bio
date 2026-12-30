/*
    This is an example showing what can be done using SpeedParse
    Running this without modification will do the following
    1 - Generate a CSV export compatible with neo4j-admin database import
    2 - Show some general statistics about your gff file
*/ 

#include "sp/sp.hpp"
#include <chrono>
#include <print>
#include <vector>
#include <span>

int main(int argc, char* argv[]) {
    std::span args(argv, argc);

    if (argc <= 1) {
        std::println("Please provide a path for a .gff file");
        return -1;
    }

    auto start_time_importing = std::chrono::steady_clock::now();
    auto gff = SP::GFFData(args[1]);
    auto end_time_importing = std::chrono::steady_clock::now();

    const auto& gffFeatures = gff.features();

    auto start_time_filtering = std::chrono::steady_clock::now();
    const auto& gffFeaturesByType = gff.getFeaturesOfType(std::vector<std::string>{
        "gene", 
        "pseudogene",
        "V_gene_segment",
        "D_gene_segment",
        "J_gene_segment",
        "C_gene_segment"
    });
    auto end_time_filtering = std::chrono::steady_clock::now();

    int total_genes = 0;
    int protein_coding_genes = 0;
    int transcribed_rnas = 0;
    int functional_genes = 0;

    auto start_time_exporting = std::chrono::steady_clock::now();    
    SP::exportCSV(gff);
    auto end_time_exporting = std::chrono::steady_clock::now();

    auto start_time_counting = std::chrono::steady_clock::now();
    for (auto i = 0; i < gffFeaturesByType.size(); i++) {
        if (gffFeaturesByType[i].SeqID.starts_with("NC_")) {
                total_genes++;
                auto btype = getAttribute(gffFeaturesByType[i], "gene_biotype=");
                if (btype.contains("protein_coding")) protein_coding_genes++;
                if (btype.contains("pseudo")) continue;
                functional_genes++;
        }
    }

    for (const auto& f : gffFeatures) {
            if (f.SeqID.starts_with("NC_")) { 
                if (f.Type == "transcript" || f.Type.contains("RNA")) transcribed_rnas++;
            }
    }
    auto end_time_counting = std::chrono::steady_clock::now();

    std::println("Total Genes: {}", total_genes);
    std::println("Functional Genes: {}", functional_genes);
    std::println("Protein Coding Genes: {}", protein_coding_genes);
    std::println("Transcribed RNAs: {}", transcribed_rnas);
    std::println("-----------------");
    std::println("Elapsed Time Importing: {}", std::chrono::duration_cast<std::chrono::milliseconds>(end_time_importing - start_time_importing));
    std::println("Elapsed Time Filtering: {}", std::chrono::duration_cast<std::chrono::milliseconds>(end_time_filtering - start_time_filtering));
    std::println("Elapsed Time Exporting CSV: {}", std::chrono::duration_cast<std::chrono::milliseconds>(end_time_exporting - start_time_exporting));
    std::println("Elapsed Time Counting: {}", std::chrono::duration_cast<std::chrono::milliseconds>(end_time_counting - start_time_counting));
    std::println("-----------------");
    std::println("CSV Files Exported As: import-nodes.csv, import-relationships.csv");
    return 0;
}