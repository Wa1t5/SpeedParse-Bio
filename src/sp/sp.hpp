#include <fstream>
#include <string>
#include <vector>
#include <string_view>
#include <charconv>
#include <filesystem>
#include <span>

#include "../../deps/csv.hpp"

bool getline_sv(std::string_view &source, std::string_view &destiny, char delim = '\n') {
    if (source.empty()) return false;
    std::size_t pos = source.find(delim);
    destiny = source.substr(0, pos);
    source.remove_prefix((pos == source.npos) ? source.size() : pos + 1);
    return true;
}

std::optional<std::string_view> getmatch_sv(std::string_view sv, std::string_view match, char delim = '\n') {
    auto start = sv.find(match);
    if (start == std::string_view::npos) return std::nullopt;
    start += match.size();
    auto end = sv.find(delim, start);
    auto start_to_end = (end == std::string_view::npos) ? std::string_view::npos : end - start;
    
    return sv.substr(start, start_to_end);
}

std::string replace_string(std::string_view str, const char& oldv, const char& newv) { 
    std::string final(str);
    std::replace(final.begin(), final.end(), oldv, newv);
    return final;
}

namespace SP {
    class Feature {
    public:
        std::string_view SeqID;
        std::string_view Source;
        std::string_view Type;
        int64_t Start = 0;
        int64_t End = 0;
        float Score = 0.0f;
        char Strand = '.';
        int Phase = -1;
        std::string_view Attributes;
    };

    class GFFData  {
    private:
        std::string mData;
        std::vector<Feature> mFeatures;
    public:
        const std::vector<Feature>& features() const { return mFeatures; };

        GFFData(std::string path) {
            auto file_size = std::filesystem::file_size(path);
            mData.resize(file_size);
            std::ifstream(path.data(), std::ios::binary).read(mData.data(), file_size);

            std::string_view sv = mData;
            std::string_view line;
            
            while (getline_sv(sv, line)) {
                std::string_view cols[9];
                
                Feature tmp;

                if (line[0] == '#') continue;
                
                for (int i = 0; i < 9; i++) {
                    getline_sv(line, cols[i], '\t');
                }
                
                tmp.SeqID = cols[0];
                tmp.Source = cols[1];
                tmp.Type = cols[2];
                std::from_chars(cols[3].data(), cols[3].data() + cols[3].size(), tmp.Start);
                std::from_chars(cols[4].data(), cols[4].data() + cols[4].size(), tmp.End);
                std::from_chars(cols[5].data(), cols[5].data() + cols[5].size(), tmp.Score);
                tmp.Strand = cols[6][0];
                std::from_chars(cols[7].data(), cols[7].data() + cols[7].size(), tmp.Phase);
                tmp.Attributes = cols[8];

                mFeatures.push_back(tmp);
            }
        };

        std::vector<Feature> getFeaturesOfType(std::span<const std::string> featureTypes) {
            std::vector<Feature> tmp;

            for (auto i = 0; i < mFeatures.size(); i++) {
                for (auto j = 0; j < featureTypes.size(); j++) {
                    if (mFeatures[i].Type == featureTypes[j]) {
                        tmp.push_back(mFeatures[i]);
                        break;
                    }
                }
            }
            return tmp;
        }
    };
    std::string_view getAttribute(const Feature& feature, std::string_view attribute) {
        return getmatch_sv(feature.Attributes, attribute, ';').value_or("");
    }

    void exportCSV(const GFFData& gff_data) {
        std::ofstream nodes("import-nodes.csv");
        std::ofstream relationships("import-relationships.csv");
        
        std::println(nodes, "id:ID(Node),:LABEL,seqID,source,start:long,end:long,score:double,strand,phase:long,name,alias:string[],target,note,dbxref:string[],ontology_term:string[],gene,transcript_id,protein_id,locus_tag,gene_synonym:string[],product,description,genome,chromosome,plasmid_name,mol_type,function,experiment,inference");
        std::println(relationships, ":START_ID(Node),:END_ID(Node),:TYPE");

        auto nodes_writer = csv::make_csv_writer(nodes);
        auto relationships_writer = csv::make_csv_writer(relationships);
        
        nodes_writer.set_auto_flush(false);
        relationships_writer.set_auto_flush(false);

        std::unordered_set<size_t> seenIDs;

        for (const auto& feature : gff_data.features()) {
            std::string ID;
            std::string_view attribID = getAttribute(feature, "ID=");
            std::string_view attribParent = getAttribute(feature, "Parent=");

            if (feature.Type == "region") ID = feature.SeqID;
            else ID = std::format("{}:{}", feature.SeqID, attribID);

            auto hash = std::hash<std::string_view>{}(ID);
            if (seenIDs.contains(hash) || attribID == "")  {
                ID = std::format("{}:{}:{}-{}", feature.SeqID, std::hash<std::string_view>{}(feature.Attributes), feature.Start, feature.End);
                hash = std::hash<std::string_view>{}(ID);
            }
            seenIDs.insert(hash);
           
            std::string link_type = (attribParent == "") ? "HAS_FEATURE" : "CONTAINS";

            nodes_writer << std::make_tuple(ID, feature.Type, feature.SeqID, feature.Source, feature.Start, 
                                            feature.End, feature.Score, std::string_view(&feature.Strand, 1), feature.Phase, getAttribute(feature, "Name="),
                                            replace_string(getAttribute(feature, "Alias="), ',', ';'), getAttribute(feature, "Target="), 
                                            getAttribute(feature, "Note="),replace_string(getAttribute(feature, "Dbxref="), ',', ';'), 
                                            replace_string(getAttribute(feature, "Ontology_term="), ',', ';'), getAttribute(feature, "gene="),getAttribute(feature, "transcript_id="),
                                            getAttribute(feature, "protein_id="), getAttribute(feature, "locus_tag="), 
                                            replace_string(getAttribute(feature, "gene_synonym="), ',', ';'), getAttribute(feature, "product="),
                                            getAttribute(feature, "description="), getAttribute(feature, "genome="), getAttribute(feature, "chromosome="), 
                                            getAttribute(feature, "plasmid-name="), getAttribute(feature, "mol_type="),
                                            getAttribute(feature, "function="), getAttribute(feature, "experiment="), getAttribute(feature, "inference="));  
            
            if (feature.Type != "region") {
                if (!attribParent.empty()) {
                    for (auto p : std::views::split(attribParent, ',')) {
                        relationships_writer << std::make_tuple(std::format("{}:{}", feature.SeqID, std::string_view(p)), ID, link_type);
                    }
                }
                else relationships_writer << std::make_tuple(feature.SeqID, ID, link_type);
            }
        }
        /*
            // Mental Model
            - genome(seqid):   
                gene -> transcript -> exon(ends here if non coding) -> CDS + intron(removed unless splicing)
                other types


    
            // id = SeqID:ID (default) SeqID:hash of attributes:start-end (if we dont have ID) SeqID (if type=region)
            // finalResult = the final product of the gene, it can be the gene itself, transcript_id

            * import-nodes.csv
            id:ID(Node),:LABEL,seqID,source,start:int,end:int,score:float,strand,phase:int,name,alias:string[],target,note,dbxref:string[],ontology_term:string[],gene,transcript_id,protein_id,locus_tag,gene_synonym:string[],product,description,genome,chromosome,plasmid_name,mol_type,function,experiment,inference
    

        
            * import-relationships.csv
            :START_ID(Node),:END_ID(Node),:TYPE
        */
    }
}