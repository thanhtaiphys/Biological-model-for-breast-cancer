import pandas as pd
from pathlib import Path
import os
import seaborn as sns
import matplotlib.pyplot as plt

current_dir = Path.cwd()

MAIN_DIRS=os.path.join(current_dir, "Results")


df = pd.read_csv(os.path.join(MAIN_DIRS,"mutisites_calculated_data.csv"))
print("Loại bỏ các dữ liệu NaN = yes")
df = df.dropna()
print("Chỉ xử lý các ca có total dose = 50 hoặc 50.4")
## Chỉ xử lý các ca có total_dose = 50 hoặc 50.4
df = df[df["dose_total"].isin([50, 50.4])]
##print(df)
print("Loại bỏ thủ công một số dữ liệu")
df = df[df["ID"] != 501]
print("Tổng số ca sau khi dã loại bỏ các dữ liệu lỗi:", len(df))

print("Thống kê số ca theo từng cơ sở (site)")
print(df["Site"].value_counts())

# Danh sách các cột cần vẽ boxplot
columns_to_plot = ["PTV_volume", "PTV_TCP", "Bladder_NTCP", "Bowel_NTCP", "FemurL_NTCP", "FemurR_NTCP"]

# Cấu hình font
sns.set_context("notebook", font_scale=1.3)

# # Biểu diễn các đại lượng theo cơ sở
# for col in columns_to_plot:
    # print(f" Boxplot của {col} theo các cơ sở")

    # output_path = os.path.join(MAIN_DIRS, f"{col}_distribution_vs_sites.png")
    # output_csv  = os.path.join(MAIN_DIRS, f"{col}_distribution_vs_sites.csv")

    # plt.figure(figsize=(10, 6))
    # sns.boxplot(data=df, x="Site", y=col)
    # plt.title(f"Distribution of {col} in different Site")
    # plt.xlabel("Site")
    # plt.ylabel(col.replace("_", " "))  # Làm nhãn đẹp hơn

    # plt.tight_layout()
    # plt.savefig(output_path, dpi=300)
    # plt.close()  # Đóng để tránh chồng lệnh vẽ
    # print(f"Hình được lưu ở {output_path}")
    # box_data = df.groupby("Site")[col].describe(percentiles=[0.25, 0.5, 0.75])
    # box_data.to_csv(output_csv)

# print("Thống kê số ca theo từng giới tính (sex)")
# print(df["Sex"].value_counts())
# # Biểu diễn các đại lượng theo giới tính
# for col in columns_to_plot:
    # print(f" Boxplot của {col} theo giới tính")

    # output_path = os.path.join(MAIN_DIRS, f"{col}_distribution_vs_sexes.png")
    # output_csv  = os.path.join(MAIN_DIRS, f"{col}_distribution_vs_sexes.csv")

    # plt.figure(figsize=(10, 6))
    # sns.boxplot(data=df, x="Sex", y=col)
    # plt.title(f"Distribution of {col} in different sexes")
    # plt.xlabel("Sex")
    # plt.ylabel(col.replace("_", " "))  # Làm nhãn đẹp hơn

    # plt.tight_layout()
    # plt.savefig(output_path, dpi=300)
    # plt.close()  # Đóng để tránh chồng lệnh vẽ
    # print(f"Hình được lưu ở {output_path}")
    # box_data = df.groupby("Sex")[col].describe(percentiles=[0.25, 0.5, 0.75])
    # box_data.to_csv(output_csv)
    
    
# Tạo cột nhóm tuổi (AgeGroup)
bins = [0, 39, 49, 59, 69, 150]
labels = ['<40', '40–49', '50–59', '60–69', '>=70']
df['AgeGroup'] = pd.cut(2025 - df['Age'], bins=bins, labels=labels, right=True)

print("Thống kê số ca theo từng nhóm tuổi")
print(df['AgeGroup'].value_counts())

# # Biểu diễn các đại lượng theo nhóm tuổi
# for col in columns_to_plot:
    # print(f" Boxplot của {col} theo các cơ sở")

    # output_path = os.path.join(MAIN_DIRS, f"{col}_distribution_vs_agegroup.png")
    # output_csv  = os.path.join(MAIN_DIRS, f"{col}_distribution_vs_agegroup.csv")

    # plt.figure(figsize=(10, 6))
    # sns.boxplot(data=df, x="AgeGroup", y=col)
    # plt.title(f"Distribution of {col} in different Age group")
    # plt.xlabel("Age group")
    # plt.ylabel(col.replace("_", " "))  # Làm nhãn đẹp hơn

    # plt.tight_layout()
    # plt.savefig(output_path, dpi=300)
    # plt.close()  # Đóng để tránh chồng lệnh vẽ
    # print(f"Hình được lưu ở {output_path}")
    # box_data = df.groupby("AgeGroup")[col].describe(percentiles=[0.25, 0.5, 0.75])
    # box_data.to_csv(output_csv)


# # Biểu diễn tương quan theo tuổi và site
# for col in columns_to_plot:
    # print(f"📈 Vẽ scatter plot giữa Age và {col}, phân theo Site")

    # # Loại bỏ NaN ở Age và col hiện tại
    # data_to_plot = df[["Age", col, "Site"]].dropna()

    # plt.figure(figsize=(10, 6))
    # sns.scatterplot(data=data_to_plot, x="Age", y=col, hue="Site", palette="tab10", alpha=1)

    # plt.title(f"Scatter plot: Age vs. {col} by Site")
    # plt.xlabel("Age (years)")
    # plt.ylabel(col.replace("_", " "))
    # plt.legend(title="Site", bbox_to_anchor=(1.05, 1), loc='upper left')  # Đưa legend ra ngoài

    # plt.tight_layout()

    # # Lưu hình
    # output_path = os.path.join(MAIN_DIRS, f"scatter_Age_vs_{col}_by_Site.png")
    # plt.savefig(output_path, dpi=300, bbox_inches="tight")
    # plt.close()
    # print(f"Hình đã lưu tại: {output_path}")
    
# # Biểu diễn tương quan theo tuổi và giới tính
# for col in columns_to_plot:
    # print(f"📈 Vẽ scatter plot giữa Age và {col}, phân theo Giới tính")

    # # Loại bỏ NaN ở Age và col hiện tại
    # data_to_plot = df[["Age", col, "Sex"]].dropna()

    # plt.figure(figsize=(10, 6))
    # sns.scatterplot(data=data_to_plot, x="Age", y=col, hue="Sex", palette="tab10", alpha=1)

    # plt.title(f"Scatter plot: Age vs. {col} by Site")
    # plt.xlabel("Age (years)")
    # plt.ylabel(col.replace("_", " "))
    # plt.legend(title="Site", bbox_to_anchor=(1.05, 1), loc='upper left')  # Đưa legend ra ngoài

    # plt.tight_layout()

    # # Lưu hình
    # output_path = os.path.join(MAIN_DIRS, f"scatter_Age_vs_{col}_by_Sex.png")
    # plt.savefig(output_path, dpi=300, bbox_inches="tight")
    # plt.close()
    # print(f"Hình đã lưu tại: {output_path}")

# print(df)

print("Tổng hợp Physical Dose")
physical_dose = ["PTV_Dmean", "PTV_HI", "PTV_CI", "Bladder_Dmean", "Bowel_Dmean", "FemurL_Dmean", "FemurR_Dmean"]
site_list = df["Site"].unique()

with open(os.path.join(MAIN_DIRS, f"Physical_Dose_Table.txt"), "w") as f:
    # Title
    f.write("Summary of Physical Dose by Site\n")
    f.write("="*173 + "\n")

    # Header row
    f.write(f"{'Site':10s} |")
    for quantity in physical_dose:
        f.write(f"{quantity:^20s}  |")
    f.write("\n")
    f.write("-"*173 + "\n")

    # Data rows
    for val in site_list:
        dff = df[df["Site"] == val]
        f.write(f"{val:10s} |")
        for quantity in physical_dose:
            f.write(f"{dff[quantity].mean():8.2f} +/- {dff[quantity].std():8.2f} |")
        f.write("\n")


