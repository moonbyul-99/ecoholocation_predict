import pandas as pd
import numpy as np
from scipy.stats import entropy
from single_gene_predict import *
from tqdm import tqdm
from functools import partial
from multiprocessing import Pool, cpu_count

def categorical_entropy(series):
    value_counts = series.value_counts()
    probs = value_counts / value_counts.sum()
    return entropy(probs, base=2)  # 以2为底，单位是bit；也可设 base=np.e 或 base=10

def entropy_df(df):
    entropy_series = df.apply(categorical_entropy)
    return entropy_series.values

def single_gene_pipe(gene_name, mi_threshold = 0.1):

    species_df = load_species_df()
    data = load_gene_data(gene_name)
    mi_df = pd.read_csv(f'mi_selection/{gene_name}_mi.csv', index_col=0)

    mutual_idx = np.intersect1d(species_df.index, data.index)
    species_df = species_df.loc[mutual_idx,:]
    data = data.loc[mutual_idx,:] 

    '''
    filter
    '''
    idx = mi_df['mutual_info'].values >= mi_threshold 
    features = mi_df.loc[idx,'feature'].values
    data = data.iloc[:,features]
    mi_df = mi_df.loc[idx,:]
    if mi_df.shape[0] == 0: 
        return None

    '''
    split
    '''
    train_idx = species_df['Order'] != 'Artiodactyla'
    test_idx = species_df['Order'] == 'Artiodactyla'

    train_df = data.loc[train_idx,:]
    test_df = data.loc[test_idx,:]

    label = species_df['eco'].values
    train_label = label[train_idx]
    test_label = label[test_idx]


    '''
    entropy calculation
    '''
    eco_data = train_df[train_label == 1]
    eco_entropy = entropy_df(eco_data)

    neco_data = train_df[train_label == 0]
    neco_entropy = entropy_df(neco_data)

    '''
    add info
    '''
    mi_df.loc[:, 'eco_entropy'] = eco_entropy
    mi_df.loc[:, 'neco_entropy'] = neco_entropy
    mi_df.loc[:,'train_size'] = train_df.shape[0]
    mi_df.loc[:,'test_size'] = test_df.shape[0]
    mi_df.loc[:,'gene'] = gene_name 

    new_idx = []
    for i in mi_df.index:
        new_idx.append(f'{gene_name}_{i}')
    mi_df.index = new_idx
    return mi_df 

def pipeline_parallel( n_jobs=None,  mi_threshold = 0.1):

    if n_jobs is None:
        n_jobs = cpu_count()
    
    file_list = os.listdir('mutation_csv')
    gene_list = [ele.split('.csv')[0] for ele in file_list]

    worker = partial(single_gene_pipe, mi_threshold=mi_threshold)
    with Pool(processes=n_jobs) as pool:
        results = list(tqdm(
            pool.imap(worker, gene_list),
            total=len(gene_list),
            desc="Feature Selection"
        ))

    # 构建结果字典
    res_df = pd.concat(results)
    res_df.to_csv('feature_stats.csv')
    return None 

if __name__ == '__main__':
    pipeline_parallel(96,0.1)