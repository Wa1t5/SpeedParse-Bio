/*
    This is an example showing what can be done using SpeedParse
    Running this without modification will do the following
    1 - Generate a CSV export compatible with neo4j-admin database import
    2 - Show some general estimatives about your gff file
*/ 

#include "sp/sp.hpp"
#include <chrono>
#include <iostream>
#include <vector>
#include <span>

int main(int argc, char* argv[]) {
    std::span args(argv, argc);

    if (argc <= 1) {
        std::cout << "Please provide a path for a .gff file";
        return -1;
    }

    auto start_time = std::chrono::steady_clock::now();
    auto gff = SP::GFFData(args[1]);
    const auto& gffFeatures = gff.features();
    const auto& gffFeaturesByType = gff.getFeaturesOfType(std::vector<std::string>{
        "gene", 
        "pseudogene",
        "V_gene_segment",
        "D_gene_segment",
        "J_gene_segment",
        "C_gene_segment"
    });

    int total_genes = 0;
    int protein_coding_genes = 0;
    int transcribed_rnas = 0;
    int functional_genes = 0;

    SP::exportCSV(gff);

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

    auto end_time = std::chrono::steady_clock::now();
    std::cout << "Total Genes: " << total_genes << std::endl;
    std::cout << "Functional Genes: " << functional_genes << std::endl;
    std::cout << "Protein Coding Genes: " << protein_coding_genes << std::endl;
    std::cout << "Transcribed RNAs: " << transcribed_rnas << std::endl;
    std::cout << "-----------------" << std::endl;
    std::cout << "Elapsed Time: " << std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time).count() << "s" << std::endl;

    return 0;
}