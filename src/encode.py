import pandas as pd
import numpy as np
from sklearn.preprocessing import OneHotEncoder

AMINO_ACID = 'ARNDCQEGHILKMFPSTWYVX'

AMINO_ACID_DIC = {}
for i in range(len(AMINO_ACID)):
    AMINO_ACID_DIC[AMINO_ACID[i]] = i 

AMINO_ACID_DIC['-'] = 21
AMINO_ACID_DIC['*'] = 21 
AMINO_ACID_DIC['unk'] = 22


def cat_encode(df):
    values = np.unique(df.values)
    for _ in values:
        if _ in AMINO_ACID_DIC.keys():          
            df[df == _] = AMINO_ACID_DIC[_]
        else:
            df[df == _] = AMINO_ACID_DIC['unk'] 
    return df 

def onehot_encode(df):
    encoder = OneHotEncoder()
    x = encoder.fit_transform(df)
    df = pd.DataFrame(x.toarray())
    df.columns = encoder.get_feature_names_out()
    return df

    
    