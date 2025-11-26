import numpy as np 
import pandas as pd 
import matplotlib.pyplot as plt
import sys 
sys.path.append('src')
from encode import * 
from sklearn.model_selection import train_test_split 
from sklearn.naive_bayes import CategoricalNB 
from sklearn.preprocessing import OrdinalEncoder
from sklearn.metrics import roc_auc_score
from sklearn.metrics import average_precision_score
from sklearn.metrics import accuracy_score
import os 
from tqdm import tqdm
from functools import partial
from multiprocessing import Pool, cpu_count

def load_species_df():
    df = pd.read_csv('species_info.csv')
    species_id = df['new_name'].values
    df.index = species_id
    return df  

def load_gene_data(gene_name):
    data = pd.read_csv(f'mutation_csv/{gene_name}.csv',index_col = 0)
    return data 

'''基于随机划分的Bayes模型评估'''
def bayes_model_pipe(df, data, test_size, random_state):
    data = cat_encode(data)
    mutual_id = np.intersect1d(data.index, df.index)

    data = data.loc[mutual_id,:]
    df = df.loc[mutual_id,:]

    print('Perform Naive Bayes training ============================')

    model = CategoricalNB(alpha = 0.1, min_categories=23)
    idx = np.arange(data.shape[0])
    label = df['eco'].values 

    train_idx,test_idx , y_train, y_test = train_test_split(idx, label, stratify=label, test_size =test_size, random_state = random_state)

    train_df = data.iloc[train_idx,:]
    test_df = data.iloc[test_idx,:] 

    model.fit(train_df, y_train)


    result = {}
    print('Peform Naive Bayes prediction ============================')
    
    '''train dataset prediction'''
    y_pred = model.predict_proba(train_df)
    y_pred = y_pred[:,1]

    auc = roc_auc_score(y_train, y_pred)
    auprc = average_precision_score(y_train, y_pred)
    acc = accuracy_score(y_train, y_pred >0.5)

    result['train_auc'] = auc
    result['train_auprc'] = auprc
    result['train_acc'] = acc 

    '''test dataset prediction'''
    y_pred = model.predict_proba(test_df)
    y_pred = y_pred[:,1]

    auc = roc_auc_score(y_test, y_pred)
    auprc = average_precision_score(y_test, y_pred)
    acc = accuracy_score(y_test, y_pred>0.5) 

    result['test_auc'] = auc
    result['test_auprc'] = auprc
    result['test_acc'] = acc

    return result 

# def bayes_pipe(test_size, random_state):
#     file_list = os.listdir('mutation_csv')
#     gene_list = [ele.split('.csv')[0] for ele in file_list]
    
#     result_dic = {}
#     for gene in tqdm(gene_list[:10]):
#         df = load_species_df()
#         data = load_gene_data(gene)
#         result = bayes_model_pipe(df, data, test_size, random_state)
#         result_dic[gene] = result
#     res_df = pd.DataFrame(result_dic)
#     res_df.to_csv(f'bayes_result_{test_size}_{random_state}.csv')

# def process_single_gene(gene, test_size, random_state):
#     """处理单个基因的函数，必须是顶层函数（不能嵌套）"""
#     df = load_species_df()
#     data = load_gene_data(gene)
#     result = bayes_model_pipe(df, data, test_size, random_state)
#     return gene, result

# def bayes_pipe_parallel(test_size, random_state, n_jobs=None):
#     if n_jobs is None:
#         n_jobs = cpu_count()

#     file_list = os.listdir('mutation_csv')
#     gene_list = [ele.split('.csv')[0] for ele in file_list]

#     # 固化 test_size 和 random_state
#     worker = partial(process_single_gene, test_size=test_size, random_state=random_state)

#     # 并行执行
#     with Pool(processes=n_jobs) as pool:
#         results = list(tqdm(
#             pool.imap(worker, gene_list),
#             total=len(gene_list),
#             desc="Bayes Pipeline"
#         ))

#     # 构建结果字典
#     result_dic = {gene: result for gene, result in results}
#     res_df = pd.DataFrame(result_dic)
#     res_df.to_csv(f'bayes_result_{test_size}_{random_state}.csv')


'''基于谱系划分的模型评估'''
def bayes_order_pipe(df, data):
    data = cat_encode(data)
    mutual_id = np.intersect1d(data.index, df.index)

    data = data.loc[mutual_id,:]
    df = df.loc[mutual_id,:]

    #print('Perform Naive Bayes training ============================')

    model = CategoricalNB(alpha = 0.1, min_categories=23)
    idx = np.arange(data.shape[0])
    label = df['eco'].values 

    # train_idx,test_idx , y_train, y_test = train_test_split(idx, label, stratify=label, test_size =test_size, random_state = random_state)
    train_idx = df['Order'].values != 'Artiodactyla'
    test_idx = df['Order'].values == 'Artiodactyla'

    y_train = label[train_idx]
    y_test = label[test_idx]

    train_df = data.iloc[train_idx,:]
    test_df = data.iloc[test_idx,:] 

    model.fit(train_df, y_train)


    result = {}
    #print('Peform Naive Bayes prediction ============================')
    
    '''train dataset prediction'''
    # y_pred = model.predict_proba(train_df)
    # y_pred = y_pred[:,1]
    y_pred = model.predict(train_df)

    auc = roc_auc_score(y_train, y_pred)
    auprc = average_precision_score(y_train, y_pred)
    acc = accuracy_score(y_train, y_pred )

    result['train_auc'] = auc
    result['train_auprc'] = auprc
    result['train_acc'] = acc 

    '''test dataset prediction'''
    # y_pred = model.predict_proba(test_df)
    # y_pred = y_pred[:,1]
    y_pred = model.predict(test_df)

    auc = roc_auc_score(y_test, y_pred)
    auprc = average_precision_score(y_test, y_pred)
    acc = accuracy_score(y_test, y_pred) 

    result['test_auc'] = auc
    result['test_auprc'] = auprc
    result['test_acc'] = acc
    result['train_size'] = train_df.shape[0]
    result['test_size'] = test_df.shape[0]

    return result 

def process_single_gene(gene):
    """处理单个基因的函数，必须是顶层函数（不能嵌套）"""
    df = load_species_df()
    data = load_gene_data(gene)
    result = bayes_order_pipe(df, data)
    return gene, result

def bayes_pipe_parallel(n_jobs=None):
    if n_jobs is None:
        n_jobs = cpu_count()

    file_list = os.listdir('mutation_csv')
    gene_list = [ele.split('.csv')[0] for ele in file_list]

    # 固化 test_size 和 random_state
    worker = partial(process_single_gene)

    # 并行执行
    with Pool(processes=n_jobs) as pool:
        results = list(tqdm(
            pool.imap(worker, gene_list),
            total=len(gene_list),
            desc="Bayes Pipeline"
        ))

    # 构建结果字典
    result_dic = {gene: result for gene, result in results}
    res_df = pd.DataFrame(result_dic)
    res_df.to_csv(f'bayes_order_result.csv')

if __name__ == '__main__':
    # bayes_pipe(0.2, 42)
    # for resolution in [0.2,0.5]:
    #     for random_state in range(1,11):
    #         bayes_pipe_parallel(resolution, random_state)
    bayes_pipe_parallel(n_jobs=96)
