import numpy as np 
import pandas as pd 
import matplotlib.pyplot as plt 
from single_gene_predict import *
import os  
from sklearn.feature_selection import mutual_info_classif
from sklearn.preprocessing import LabelEncoder
from tqdm import tqdm
from functools import partial
from multiprocessing import Pool, cpu_count
def single_gene_pipe(gene_name, save_dir, mi_threshold = 0.1):
    '''
    对单个基因，进行特征过滤
    '''

    species_df = load_species_df()
    data = load_gene_data(gene_name) 
    mutual_idx = np.intersect1d(species_df.index, data.index)   
    data = data.loc[mutual_idx,:]
    species_df = species_df.loc[mutual_idx,:]
    p1 = data.shape[1]

    train_idx = species_df['Order'] != 'Artiodactyla'
    test_idx = species_df['Order'] == 'Artiodactyla'

    train_df = data.loc[train_idx,:]
    test_df = data.loc[test_idx,:]

    label = species_df['eco'].values
    train_label = label[train_idx]
    test_label = label[test_idx]

    '''
    过滤无效特征
    '''

    idx_1 = train_df.nunique() > 1
    train_df = train_df.loc[:,idx_1]
    p2 = train_df.shape[1]

    '''
    过滤低互信息量的特征
    '''

    y = train_label 
    df_encoded = train_df.copy()
    for col in train_df.columns:
        le = LabelEncoder()
        df_encoded[col] = le.fit_transform(train_df[col].astype(str))  # 防止 NaN 报错

    X = df_encoded.values
    discrete_flags = [True] *X.shape[1]

    mi_scores = mutual_info_classif(
        X, y,
        discrete_features=discrete_flags,
        random_state=42  
    )

    mi_df = pd.DataFrame({
        'feature': df_encoded.columns,
        'mutual_info': mi_scores
    }).sort_values('mutual_info', ascending=False)

    mi_df.to_csv(os.path.join(save_dir, f'{gene_name}_mi.csv'))

    idx_2 = mi_df['mutual_info'].values > mi_threshold

    return gene_name, {'raw_feature': p1,
                        'feature_1': p2,
                        'feature_2': idx_2.sum(),
                        'train_size': train_df.shape[0],
                        'test_size': test_df.shape[0],}

def pipeline_parallel(save_dir, n_jobs=None,  mi_threshold = 0.1):
    os.makedirs(save_dir, exist_ok=True)

    if n_jobs is None:
        n_jobs = cpu_count()
    
    file_list = os.listdir('mutation_csv')
    gene_list = [ele.split('.csv')[0] for ele in file_list]

    worker = partial(single_gene_pipe, save_dir = save_dir, mi_threshold=mi_threshold)
    with Pool(processes=n_jobs) as pool:
        results = list(tqdm(
            pool.imap(worker, gene_list),
            total=len(gene_list),
            desc="Feature Selection"
        ))

    # 构建结果字典
    result_dic = {gene: result for gene, result in results}
    res_df = pd.DataFrame(result_dic)
    res_df.to_csv('feature_stats.csv')

if __name__ == '__main__':
    pipeline_parallel(save_dir='mi_selection', n_jobs=96)

