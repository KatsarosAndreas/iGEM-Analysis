import pandas as pd
import os
from pathlib import Path

mapper_path = Path(__file__).parent.parent / "data" / "GPL21572-124634.xlsx"
original_data_path = Path(__file__).parent.parent / "data" / "GSE134358_series_matrix.xlsx"
output_path = Path(__file__).parent.parent / "data" / "preprocessed_data.xlsx"

if not os.path.exists(mapper_path):
    print(f"Error: Mapper file not found at {mapper_path}")
    exit()

if not os.path.exists(original_data_path):
    print(f"Error: Original data file not found at {original_data_path}")
    exit()

df_mapper = pd.read_excel(mapper_path, usecols=[0, 15])
df_mapper.columns = ["ID", "miRNA_id"]
df_mapper["ID"] = df_mapper["ID"].astype(str).str.strip()

mapping_dict = df_mapper.set_index("ID")["miRNA_id"].to_dict()

def preprocess_excel(file_path):
    try:
        df = pd.read_excel(file_path, header=None)
    except Exception as e:
        print(f"Error reading original data file: {e}")
        return

    df_filtered = pd.concat([df.iloc[37:38], df.iloc[63:]], ignore_index=True)
    df_filtered.iloc[0, 0] = ""

    disease_row = df_filtered.iloc[0]
    selected_columns = [0]

    label_map = {}
    for col_index in range(1, len(disease_row)):
        label = str(disease_row[col_index]).strip().lower()
        if "sepsis" in label:
            label_map[col_index] = 1
            selected_columns.append(col_index)
        elif "healthy" in label or "noninfectious" in label:
            label_map[col_index] = 0
            selected_columns.append(col_index)

    df_filtered = df_filtered.iloc[:, selected_columns]

    for col_index, binary_value in label_map.items():
        df_filtered.iat[0, selected_columns.index(col_index)] = binary_value

    processed_rows = []
    record_count = 1

    for row in df_filtered.iloc[1:].itertuples(index=False, name=None):
        print(f"Processing row {record_count}")
        record_count += 1
        query_id = str(row[0]).strip()

        mapped_value = mapping_dict.get(query_id, "")
        mapped_value = str(mapped_value).strip()

        if mapped_value and mapped_value.startswith("hsa"):
            row = list(row)
            row[0] = mapped_value
            processed_rows.append(row)

    if processed_rows:
        df_processed = pd.DataFrame([df_filtered.iloc[0].tolist()] + processed_rows)
    else:
        df_processed = df_filtered.iloc[:1]

    df_processed.to_excel(output_path, index=False, header=False)
    print(f"Preprocessed data saved as 'preprocessed_data.xlsx' with {len(df_processed)} rows.")

preprocess_excel(original_data_path)
