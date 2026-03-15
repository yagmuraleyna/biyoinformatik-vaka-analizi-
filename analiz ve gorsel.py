import pandas as pd
from Bio import SeqIO
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt

def rapor_olustur():
    veriler = []
    # 1. Veriyi okuma ve hesaplama
    for okuma in SeqIO.parse("barcode77.fastq", "fastq"):
        uzunluk = len(okuma.seq)
        gc = (okuma.seq.count("G") + okuma.seq.count("C")) / uzunluk * 100
        kalite = np.mean(okuma.letter_annotations["phred_quality"])
        veriler.append([okuma.id, gc, uzunluk, kalite])
    
    df = pd.DataFrame(veriler, columns=["ID", "GC", "Boyut", "Kalite"])
    df.to_csv("read_statistics.csv", index=False)
    
    # 2. Grafik hazırlama (Dağılımları göstermek için)
    plt.figure(figsize=(15, 5))
    plt.subplot(1, 3, 1); sns.histplot(df['GC'], color='green').set_title('GC Dağılımı')
    plt.subplot(1, 3, 2); sns.histplot(df['Boyut'], color='blue').set_title('Okuma Uzunlukları')
    plt.subplot(1, 3, 3); sns.boxplot(y=df['Kalite'], color='red').set_title('Kalite Skorları')
    plt.tight_layout()
    plt.savefig("grafikler.png")
    print("Analiz bitti! grafikler.png ve read_statistics.csv oluştu.")

if __name__ == "__main__":
    rapor_olustur()