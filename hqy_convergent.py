#!/usr/bin/env python3
import os
import re
import glob
from Bio import Phylo
from io import StringIO
import sys

# 配置参数
rst_dir = "../730-construct_ancestor/rst/"
mutation_file = "all_mutation"
output_files = {
    "group1": "echolocation_convergence_group1.CD",
    "group2": "echolocation_convergence_group2.CD", 
    "group3": "echolocation_convergence_group3.CD"
}

# 从参考树中获取完整的物种关系
reference_tree_str = """((((Solenodon_paradoxus,(Erinaceus_europaeus,((Uropsilus_gracilis,Uropsilus_atronates),((Scaptonyx_fusicaudus,Condylura_cristata),Talpa_occidentalis)))),((((Acinonyx_jubatus,(Canis_familiaris,((Enhydra_lutris_kenyoni,(Odobenus_rosmarus_divergens,Leptonychotes_weddellii)),(Ailuropoda_melanoleuca,Ursus_maritimus)))),(Equus_caballus,Ceratotherium_simum_simum)),((Vicugna_pacos,Camelus_ferus),((((Kogia_breviceps,Physeter_catodon),((Lipotes_vexillifer,(((Delphinapterus_leucas,Monodon_monoceros),(Neophocaena_asiaeorientalis,Phocoena_sinus)),(Orcinus_orca,(Lagenorhynchus_obliquidens,(((Globicephala_melas,Pseudorca_crassidens),Grampus_griseus),((Delphinus_delphis,Tursiops_truncatus),Sousa_chinensis)))))),Mesoplodon_densirostris)),(Balaena_mysticetus,(Eschrichtius_robustus,Balaenoptera_acutorostrata_scammoni))),((((Bison_bison_bison,Bos_taurus),Bubalus_bubalis),(Pantholops_hodgsonii,(Capra_hircus,Ovis_aries))),Odocoileus_virginianus_texanus)))),(((Hipposideros_armiger,Rhinolophus_sinicus),(((Pteropus_alecto,Pteropus_vampyrus),(Rousettus_aegyptiacus,Rousettus_leschenaultii)),Cynopterus_sphinx)),((Pteronotus_mesoamericanus,(((Sturnira_hondurensis,Artibeus_jamaicensis),Phyllostomus_discolor),Desmodus_rotundus)),(Molossus_molossus,((Myotis_davidii,(Pipistrellus_kuhlii,Eptesicus_fuscus)),Miniopterus_natalensis)))))),(((Oryctolagus_cuniculus,Ochotona_princeps),((Marmota_marmota_marmota,Ictidomys_tridecemlineatus),(((Typhlomys_cinereus,((Microtus_ochrogaster,(Mus_musculus,Meriones_unguiculatus)),Nannospalax_galili)),Jaculus_jaculus),((Heterocephalus_glaber,Fukomys_damarensis),(Octodon_degus,Cavia_porcellus))))),((Propithecus_coquereli,((Callithrix_jacchus,(Cebus_capucinus,Saimiri_boliviensis)),((Nomascus_leucogenys,((Gorilla_gorilla,(Homo_sapiens,Pan_troglodytes)),Pongo_abelii)),((Chlorocebus_sabaeus,((Papio_anubis,(Mandrillus_leucophaeus,Cercocebus_atys)),Macaca_mulatta)),(Rhinopithecus_bieti,(Piliocolobus_tephrosceles,Colobus_angolensis)))))),Tupaia_belangeri))),(((Procavia_capensis,Trichechus_manatus_latirostris),Loxodonta_africana),(Chrysochloris_asiatica,Echinops_telfairi)));"""

# 齿鲸物种列表
odontocete_species = [
    'Kogia_breviceps', 'Physeter_catodon', 'Lipotes_vexillifer',
    'Delphinapterus_leucas', 'Monodon_monoceros', 'Neophocaena_asiaeorientalis',
    'Phocoena_sinus', 'Orcinus_orca', 'Lagenorhynchus_obliquidens',
    'Globicephala_melas', 'Pseudorca_crassidens', 'Grampus_griseus',
    'Delphinus_delphis', 'Tursiops_truncatus', 'Sousa_chinensis',
    'Mesoplodon_densirostris'
]

# 第一组：所有蝙蝠物种列表
bat_all_species = [
    'Hipposideros_armiger', 'Rhinolophus_sinicus', 'Pteropus_alecto',
    'Pteropus_vampyrus', 'Rousettus_aegyptiacus', 'Rousettus_leschenaultii',
    'Cynopterus_sphinx', 'Pteronotus_mesoamericanus', 'Sturnira_hondurensis',
    'Artibeus_jamaicensis', 'Phyllostomus_discolor', 'Desmodus_rotundus',
    'Molossus_molossus', 'Myotis_davidii', 'Pipistrellus_kuhlii',
    'Eptesicus_fuscus', 'Miniopterus_natalensis'
]

# 第二组：回声定位大蝙蝠物种列表
bat_large_species = [
    'Hipposideros_armiger', 'Rhinolophus_sinicus'
]

# 第三组：回声定位小蝙蝠物种列表
bat_small_species = [
    'Pteronotus_mesoamericanus', 'Sturnira_hondurensis', 'Artibeus_jamaicensis',
    'Phyllostomus_discolor', 'Desmodus_rotundus', 'Molossus_molossus',
    'Myotis_davidii', 'Pipistrellus_kuhlii', 'Eptesicus_fuscus', 
    'Miniopterus_natalensis'
]

def parse_tree_with_internal_labels(tree_str):
    """解析带有内部节点标签的树"""
    try:
        # 首先清理树字符串
        tree_str = tree_str.strip()
        if tree_str.endswith(';'):
            tree_str = tree_str[:-1]
        
        # 使用Bio.Phylo解析树
        tree = Phylo.read(StringIO(tree_str), "newick")
        return tree
    except Exception as e:
        print(f"Error parsing tree: {e}")
        return None

def find_ancestor_node(tree, target_species, clade_name):
    """找到包含目标物种的祖先节点"""
    try:
        # 找到树中存在的目标物种
        existing_species = []
        for clade in tree.find_clades():
            if clade.name and any(species in clade.name for species in target_species):
                existing_species.append(clade)
        
        if not existing_species:
            print(f"    No {clade_name} species found in tree")
            return None
        
        # 找到这些物种的最近共同祖先
        if len(existing_species) == 1:
            mrca = existing_species[0]
        else:
            mrca = tree.common_ancestor(existing_species)
        
        # 关键修改：如果MRCA没有名称，但我们有confidence值（节点标签），使用它
        if mrca.name:
            node_name = mrca.name
        elif hasattr(mrca, 'confidence') and mrca.confidence is not None:
            # 使用confidence作为节点ID（这是RST文件中节点的数字标签）
            node_name = str(int(mrca.confidence))
        else:
            # 如果既没有名称也没有confidence，向上查找直到找到有名称或confidence的节点
            current = mrca
            while current and not current.name and (not hasattr(current, 'confidence') or current.confidence is None):
                if hasattr(current, 'parent') and current.parent:
                    current = current.parent
                else:
                    break
            
            if current and current.name:
                node_name = current.name
            elif current and hasattr(current, 'confidence') and current.confidence is not None:
                node_name = str(int(current.confidence))
            else:
                print(f"    {clade_name} MRCA found but no node name or confidence")
                return None
        
        print(f"    Found {clade_name} ancestor: {node_name}")
        return node_name
            
    except Exception as e:
        print(f"Error finding {clade_name} ancestor: {e}")
        return None

def extract_ancestors_biopython(rst_file, gene_name):
    """使用Bio.Phylo提取祖先节点"""
    try:
        with open(rst_file, 'r') as f:
            lines = f.readlines()
        
        # 查找带标签的树 - 修改搜索模式
        labeled_tree = ''
        for i, line in enumerate(lines):
            if 'tree with node labels' in line.lower() or 'treeview' in line.lower():
                # 下一行就是树结构
                if i + 1 < len(lines):
                    labeled_tree = lines[i+1].strip()
                break
        
        if not labeled_tree:
            print(f"    No labeled tree found for {gene_name}")
            return None
        
        # 解析树
        tree = parse_tree_with_internal_labels(labeled_tree)
        if not tree:
            return None
        
        # 找到齿鲸祖先节点
        cetacean_ancestor = find_ancestor_node(tree, odontocete_species, "cetacean")
        
        # 找到第一组：所有蝙蝠祖先节点
        bat_all_ancestor = find_ancestor_node(tree, bat_all_species, "bat_all")
        
        # 找到第二组：回声定位大蝙蝠祖先节点
        bat_large_ancestor = find_ancestor_node(tree, bat_large_species, "bat_large")
        
        # 找到第三组：回声定位小蝙蝠祖先节点
        bat_small_ancestor = find_ancestor_node(tree, bat_small_species, "bat_small")
        
        if cetacean_ancestor and bat_all_ancestor and bat_large_ancestor and bat_small_ancestor:
            return {
                'cetacean': cetacean_ancestor, 
                'bat_all': bat_all_ancestor,
                'bat_large': bat_large_ancestor,
                'bat_small': bat_small_ancestor
            }
        else:
            return None
            
    except Exception as e:
        print(f"Error processing {rst_file}: {e}")
        return None

def analyze_mutations_group(gene_name, site, mutation_data, nodes, group_name, target_bat_node, out_fh):
    """分析特定组的趋同突变"""
    mutation_high = mutation_data[4] if len(mutation_data) > 4 else ""
    if not mutation_high:
        return 0
    
    mutations = mutation_high.split(';')
    
    # 目标终止节点
    typhlomys_target = "Typhlomys_cinereus"
    cetacean_target = f"AN.{nodes['cetacean']}"
    bat_target = f"AN.{target_bat_node}"
    
    # 存储每个目标终止节点的氨基酸变化
    aa_by_target = {}
    
    for mutation in mutations:
        # 解析突变：格式为 L90I(161-Typhlomys_cinereus:1.000)
        match = re.match(r'^(\S)(\d+)(\S)\([^-]+-(\S+):', mutation)
        if match:
            orig_aa, pos, derived_aa, end_node = match.groups()
            
            # 检查是否是我们的目标终止节点
            if end_node in [typhlomys_target, cetacean_target, bat_target]:
                aa_by_target[end_node] = f"{orig_aa}{pos}{derived_aa}"
    
    # 检查趋同：至少两个目标终止节点有完全相同的氨基酸变化
    aa_counts = {}
    for target, aa_change in aa_by_target.items():
        aa_counts[aa_change] = aa_counts.get(aa_change, 0) + 1
    
    convergence_found = 0
    for aa_change, count in aa_counts.items():
        if count >= 2:
            # 找到趋同！
            convergent_targets = [target for target, change in aa_by_target.items() 
                                if change == aa_change]
            
            lineages_str = '-'.join(convergent_targets)
            
            # 转换为可读的支系名称
            readable_names = {
                typhlomys_target: "Typhlomys_cinereus",
                cetacean_target: "cetacean_ancestor",
                bat_target: f"{group_name}_bat_ancestor"
            }
            
            readable_lineages = [readable_names.get(target, target) 
                               for target in convergent_targets]
            readable_str = '-'.join(readable_lineages)
            
            out_fh.write(f"{gene_name}\t{site}\tconvergence\t{aa_change}\t{lineages_str}\t{readable_str}\n")
            
            # 实时输出找到的趋同位点
            print(f"  *** {group_name.upper()} CONVERGENCE: {gene_name}, Site {site} - {aa_change} in {readable_str} ***")
            
            convergence_found += 1
    
    return convergence_found

def main():
    # 检查Bio.Phylo是否可用
    try:
        from Bio import Phylo
        from io import StringIO
        print("Bio.Phylo is available - using professional tree parsing")
    except ImportError:
        print("ERROR: Bio.Phylo is not available. Please install it with:")
        print("  pip install biopython")
        sys.exit(1)
    
    print("Starting convergence analysis with Bio.Phylo")
    print("Using professional phylogenetic tree parsing")
    print("Three groups analysis:")
    print("  Group 1: All bats - Cetaceans - Typhlomys_cinereus")
    print("  Group 2: Echolocating large bats - Cetaceans - Typhlomys_cinereus") 
    print("  Group 3: Echolocating small bats - Cetaceans - Typhlomys_cinereus\n")
    
    # 打开输出文件
    output_fhs = {}
    for group_name, output_file in output_files.items():
        output_fhs[group_name] = open(output_file, 'w')
        output_fhs[group_name].write("gene\tsite\ttype\tmutation\tlineages\tlineage_names\n")
    
    with open("gene_ancestor_nodes_biopython.txt", 'w') as node_fh:
        node_fh.write("gene\tcetacean_ancestor\tbat_all_ancestor\tbat_large_ancestor\tbat_small_ancestor\n")
        
        # 存储所有基因的节点信息
        all_gene_nodes = {}
        
        print("Phase 1: Extracting ancestor nodes for ALL genes...")
        
        # 处理所有rst文件
        rst_files = glob.glob(os.path.join(rst_dir, "*.fas"))
        total_genes = len(rst_files)
        
        for i, rst_file in enumerate(rst_files):
            if (i + 1) % 100 == 0:
                print(f"  Processed {i+1}/{total_genes} RST files")
            
            gene_name = os.path.basename(rst_file)
            nodes = extract_ancestors_biopython(rst_file, gene_name)
            
            if nodes:
                all_gene_nodes[gene_name] = nodes
                node_fh.write(f"{gene_name}\tAN.{nodes['cetacean']}\tAN.{nodes['bat_all']}\tAN.{nodes['bat_large']}\tAN.{nodes['bat_small']}\n")
                print(f"  {gene_name}: cetacean=AN.{nodes['cetacean']}, bat_all=AN.{nodes['bat_all']}, bat_large=AN.{nodes['bat_large']}, bat_small=AN.{nodes['bat_small']}")
            else:
                print(f"  WARNING: Could not find ancestor nodes for {gene_name}")
        
        print("Phase 2: Analyzing mutations for convergence in three groups...")
        
        # 处理突变文件
        convergent_counts = {"group1": 0, "group2": 0, "group3": 0}
        processed_genes = 0
        
        with open(mutation_file, 'r') as mut_fh:
            header = mut_fh.readline()  # 跳过标题行
            
            for line in mut_fh:
                fields = line.strip().split('\t')
                if len(fields) < 5:
                    continue
                
                gene_name = fields[0]
                site = fields[1]
                
                # 跳过没有高置信度突变的位点
                if not fields[2] or int(fields[2]) <= 0:
                    continue
                
                # 跳过没有节点映射的基因
                if gene_name not in all_gene_nodes:
                    continue
                
                processed_genes += 1
                nodes = all_gene_nodes[gene_name]
                
                # 分别分析三组的趋同突变
                found1 = analyze_mutations_group(gene_name, site, fields, nodes, "group1", nodes['bat_all'], output_fhs["group1"])
                found2 = analyze_mutations_group(gene_name, site, fields, nodes, "group2", nodes['bat_large'], output_fhs["group2"])
                found3 = analyze_mutations_group(gene_name, site, fields, nodes, "group3", nodes['bat_small'], output_fhs["group3"])
                
                if found1:
                    convergent_counts["group1"] += found1
                if found2:
                    convergent_counts["group2"] += found2
                if found3:
                    convergent_counts["group3"] += found3
                
                # 每处理10000个位点输出一次进度
                if processed_genes % 10000 == 0:
                    print(f"  Processed {processed_genes} sites")
                    print(f"    Group1: {convergent_counts['group1']} convergent sites")
                    print(f"    Group2: {convergent_counts['group2']} convergent sites")
                    print(f"    Group3: {convergent_counts['group3']} convergent sites")
        
        # 关闭输出文件
        for fh in output_fhs.values():
            fh.close()
        
        print("\n=== ANALYSIS COMPLETE ===")
        print(f"Extracted nodes for {len(all_gene_nodes)} genes")
        print(f"Processed {processed_genes} sites with mutations")
        print("Convergent sites found:")
        print(f"  Group 1 (All bats): {convergent_counts['group1']} sites")
        print(f"  Group 2 (Large bats): {convergent_counts['group2']} sites")
        print(f"  Group 3 (Small bats): {convergent_counts['group3']} sites")
        print("Results saved to:")
        for group_name, output_file in output_files.items():
            print(f"  - {output_file} ({group_name} convergence results)")
        print("  - gene_ancestor_nodes_biopython.txt (node mappings)")

if __name__ == "__main__":
    main()