# import argparse
# import re
# import pandas as pd
# from rdkit import Chem
# from rdkit.Chem.Draw import rdMolDraw2D  
# import base64

# def step1_identify_nitrogens(df):
#     # Step 1: Index Nitrogens
#     if "Nitrogen_Index" not in df.columns:
#         expanded = []
#         for _, row in df.iterrows():
#             smi = row.get("SMILES")
#             if pd.isna(smi) or str(smi).strip() == "":
#                 continue
#             mol = Chem.MolFromSmiles(smi)
#             if mol is None:
#                 continue
#             for atom in mol.GetAtoms():
#                 if atom.GetSymbol() == "N":
#                     newrow = row.to_dict().copy()
#                     newrow["Nitrogen_Index"] = str(int(atom.GetIdx()))
#                     expanded.append(newrow)
#         df = pd.DataFrame(expanded)

#     # Now annotate each row: place the Nitrogen index (if that index is secondary or tertiary)
#     sec_col = []
#     ter_col = []
#     normalized_nit_col = []  # normalized Nitrogen_Index strings (guaranteed integer strings or empty)

#     for _, row in df.iterrows():
#         smi = row.get("SMILES")
#         nit_val = row.get("Nitrogen_Index")

#         # defaults (use empty strings to avoid float/NaN)
#         sec_val = ""
#         ter_val = ""
#         normalized_nit = ""

#         if pd.isna(smi) or pd.isna(nit_val):
#             sec_col.append(sec_val)
#             ter_col.append(ter_val)
#             normalized_nit_col.append(normalized_nit)
#             continue

#         mol = Chem.MolFromSmiles(smi)
#         if mol is None:
#             sec_col.append(sec_val)
#             ter_col.append(ter_val)
#             normalized_nit_col.append(normalized_nit)
#             continue

#         # nit_val might be "12" or "12,13" etc. Normalize into integer indices.
#         parts = [p.strip() for p in str(nit_val).split(",") if p.strip() != ""]
#         idxs = []
#         for p in parts:
#             try:
#                 # int(float(...)) is robust if someone accidentally has "12.0"
#                 idx = int(float(p))
#                 idxs.append(idx)
#             except Exception:
#                 # skip malformed parts
#                 continue

#         # save normalized Nitrogen_Index as comma-joined integers (or empty string)
#         normalized_nit = ",".join(map(str, idxs)) if idxs else ""
#         normalized_nit_col.append(normalized_nit)

#         sec_hits = []
#         ter_hits = []
#         for idx in idxs:
#             if idx < 0 or idx >= mol.GetNumAtoms():
#                 continue
#             atom = mol.GetAtomWithIdx(idx)
#             if atom.GetSymbol() != "N":
#                 continue
#             degree = atom.GetDegree()  # heavy-atom neighbor count
#             if degree == 2:
#                 sec_hits.append(str(idx))   # store as plain integer-string
#             elif degree == 3:
#                 ter_hits.append(str(idx))

#         sec_val = ",".join(sec_hits) if sec_hits else ""
#         ter_val = ",".join(ter_hits) if ter_hits else ""

#         sec_col.append(sec_val)
#         ter_col.append(ter_val)

#     # assign the string columns (no floats possible)
#     df["Nitrogen_Index"] = normalized_nit_col
#     df["Secondary_Nitrogen_Index"] = sec_col
#     df["Tertiary_Nitrogen_Index"] = ter_col

#     # ensure no literal "nan" strings
#     df[["Nitrogen_Index", "Secondary_Nitrogen_Index", "Tertiary_Nitrogen_Index"]] = \
#         df[["Nitrogen_Index", "Secondary_Nitrogen_Index", "Tertiary_Nitrogen_Index"]].fillna("")
    
#     return df

# def step3_identify_tertiary_nitrogens(df):
#     # Step 3: Identify tertiary nitrogens (Score -4)
#     tertiary_status_list = []

#     for _, row in df.iterrows():
#         smi = row.get('SMILES')
#         n_idx_str = row.get('Nitrogen_Index')
#         score = 0
        
#         if pd.notna(smi) and pd.notna(n_idx_str) and str(n_idx_str).strip():
#             try:
#                 idx = int(float(n_idx_str))
#                 mol = Chem.MolFromSmiles(smi)
#                 if mol and 0 <= idx < mol.GetNumAtoms():
#                     atom = mol.GetAtomWithIdx(idx)
                    
#                     # Count heavy atom neighbors
#                     heavy_neighbors = sum(1 for nbr in atom.GetNeighbors() if nbr.GetSymbol() != 'H')
#                     if heavy_neighbors == 3:
#                         score = -4
#             except (ValueError, TypeError, RuntimeError):
#                 pass  # Keep score at 0 if conversion or RDKit fails
        
#         tertiary_status_list.append(score)

#     df['Tertiary_Nitrogen_Present'] = tertiary_status_list
#     return df

# def step4_identify_tertiary_nh_with_bulky_groups(df):
#     # Step 4: Identify tertiary NH with bulky groups attached to NH directly (Score -1)
#     def is_tertiary(atom):
#         return atom.GetDegree() == 3 and atom.GetTotalNumHs() == 0

#     def get_substituent_size(n_atom, exclude_idx):
#         """Count heavy atoms in a substituent excluding the nitrogen atom."""
#         visited = set()
#         stack = [exclude_idx]
#         count = 0
#         while stack:
#             idx = stack.pop()
#             if idx in visited:
#                 continue
#             visited.add(idx)
#             atom = n_atom.GetOwningMol().GetAtomWithIdx(idx)
#             if atom.GetAtomicNum() > 1:  # heavy atom
#                 count += 1
#             for nbr in atom.GetNeighbors():
#                 if nbr.GetIdx() not in visited and nbr.GetIdx() != n_atom.GetIdx():
#                     stack.append(nbr.GetIdx())
#         return count

#     def is_bulky(n_atom):
#         for nbr in n_atom.GetNeighbors():
#             size = get_substituent_size(n_atom, nbr.GetIdx())
#             if size > 2:  # larger than ethyl
#                 return True
#         return False

#     results = []
#     for _, row in df.iterrows():
#         smi = row['SMILES']
#         n_idx_str = row.get('Nitrogen_Index')
        
#         new_row = row.to_dict()
#         new_row['3° NH w bulky functional group'] = 0

#         if pd.notna(smi) and pd.notna(n_idx_str) and str(n_idx_str).strip():
#             try:
#                 idx = int(float(n_idx_str))
#                 mol = Chem.MolFromSmiles(smi)
                
#                 if mol and 0 <= idx < mol.GetNumAtoms():
#                     n_atom = mol.GetAtomWithIdx(idx)
                    
#                     if is_tertiary(n_atom) and is_bulky(n_atom):
#                         new_row['3° NH w bulky functional group'] = -1
#             except (ValueError, TypeError, RuntimeError):
#                 pass # keep 0
        
#         results.append(new_row)

#     df = pd.DataFrame(results)
#     return df

# def step5_aromatic_dialkyl_3_amine_w_ewg(df):
#     # Step 5: Aromatic dialkyl 3° amine w EWG (Score -1)
#     # Function to check if an atom is part of an alkyl group (non-aromatic carbon chain)
#     def is_alkyl(atom):
#         return atom.GetSymbol() == 'C' and not atom.GetIsAromatic()

#     # Function to get atoms in an aromatic ring connected to a given atom
#     def get_aromatic_ring(atom):
#         mol = atom.GetOwningMol()
#         ring_info = mol.GetRingInfo()
#         for ring in ring_info.AtomRings():
#             if atom.GetIdx() in ring:
#                 if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
#                     return ring
#         return []

#     # Function to check for strong electron withdrawing groups on a ring
#     def has_electron_withdrawing_group(mol, ring_atoms):
#         ew_patterns = {
#             "Nitro": Chem.MolFromSmarts("[N+](=O)[O-]"),          # –NO2
#             "Cyano": Chem.MolFromSmarts("C#N"),                   # –CN
#             "Carbonyl": Chem.MolFromSmarts("C(=O)[#6,#1]"),       # Carbonyl general (C=O attached to C or H)
#             "Aldehyde": Chem.MolFromSmarts("[CX3H1](=O)[#6]"),    # –CHO
#             "CarboxylicAcid": Chem.MolFromSmarts("C(=O)[OH]"),    # –COOH
#             "Ester": Chem.MolFromSmarts("C(=O)O[#6]"),            # –COOR
#             "Sulfonyl": Chem.MolFromSmarts("S(=O)(=O)[OH,#6]"),   # –SO3H or sulfone derivatives
#             "Trifluoromethyl": Chem.MolFromSmarts("C(F)(F)F")     # –CF3
#         }

#         matched_groups = []
#         for atom_idx in ring_atoms:
#             atom = mol.GetAtomWithIdx(atom_idx)
#             for nbr in atom.GetNeighbors():
#                 if nbr.GetIdx() not in ring_atoms:  # substituent attached to ring
#                     for name, patt in ew_patterns.items():
#                         if mol.HasSubstructMatch(patt):
#                             matched_groups.append(name)

#         return list(set(matched_groups)) if matched_groups else None

#     # Prepare output list
#     results = []

#     for _, row in df.iterrows():
#         smi = row['SMILES']
#         n_idx_val = row['Tertiary_Nitrogen_Index']

#         # ✅ Check if SMILES or Tertiary_Nitrogen_Index is NaN or invalid
#         if pd.isna(smi) or pd.isna(n_idx_val):
#             row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
#             results.append(row)
#             continue

#         try:
#             n_idx = int(n_idx_val)  # Ensure it's an integer
#         except (ValueError, TypeError):
#             row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
#             results.append(row)
#             continue

#         mol = Chem.MolFromSmiles(smi)
#         if mol is None or n_idx >= mol.GetNumAtoms():
#             row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
#             results.append(row)
#             continue

#         nitrogen = mol.GetAtomWithIdx(n_idx)

#         # Check if nitrogen is tertiary (3 substituents)
#         neighbors = nitrogen.GetNeighbors()
#         if len(neighbors) != 3:
#             row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
#             results.append(row)
#             continue

#         # Classify substituents
#         alkyl_count = 0
#         aromatic_ring_found = False
#         ring_atoms = []

#         for nbr in neighbors:
#             if is_alkyl(nbr):
#                 alkyl_count += 1
#             elif nbr.GetIsAromatic():
#                 aromatic_ring_found = True
#                 ring_atoms = get_aromatic_ring(nbr)

#         if alkyl_count >= 2 and aromatic_ring_found and ring_atoms:
#             ewg_list = has_electron_withdrawing_group(mol, ring_atoms)
#             if ewg_list:
#                 row['Aromatic dialkyl 3° amine w EWG on ring'] = -1
#             else:
#                 row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
#         else:
#             row['Aromatic dialkyl 3° amine w EWG on ring'] = 0

#         results.append(row)

#     df = pd.DataFrame(results)
#     return df

# def step6_nitrosation_centers_other_than_n(df):
#     # Step 6: Nitrosation centers other than N responsible for O-, C-, S-Nitrosation (Score -1)
#     # Define SMARTS patterns for functional groups
#     patterns = {
#         "phenolic_oh": Chem.MolFromSmarts("[OX2H][c]"),  # -OH attached to aromatic carbon
#         "aliphatic_oh": Chem.MolFromSmarts("[CX4][OX2H]"),  # alcohol
#         "sulfonamide": Chem.MolFromSmarts("[$([SX4](=O)(=O)[NX3H2,NX3H,NX3])]"),  # sulfonamide
#         "thiol": Chem.MolFromSmarts("[SX2H]"),  # thiol
#         "aliphatic_carbon": Chem.MolFromSmarts("[CX4;!R]"),  # aliphatic carbon (not in ring)
#         "primary_aromatic_amine": Chem.MolFromSmarts("[NX3H2][c]")  # primary amine attached to aromatic carbon
#     }

#     # Initialize new column
#     df["reaction_centers_other_than_N"] = 0

#     # Process each SMILES
#     for i, smi in enumerate(df["SMILES"]):
#         mol = Chem.MolFromSmiles(smi)
#         if mol is None:
#             continue  # skip invalid SMILES
        
#         found = False
#         for name, patt in patterns.items():
#             if mol.HasSubstructMatch(patt):
#                 found = True
#                 break
        
#         if found:
#             df.at[i, "reaction_centers_other_than_N"] = -1
    
#     return df

# def step7_2_amine_with_pka_gt_9_5(df):
#     # Step 7: 2° amine with pKa > 9.5 (Score -2)
#     # Initialize new columns with default value 0
#     df["2° amine w pKa > 9.5"] = 0

#     # Ensure pKa_25 is numeric, coercing errors
#     pka_numeric = pd.to_numeric(df["pKa_25"], errors='coerce')

#     # Apply logic for secondary amines
#     df.loc[(df["Secondary_Nitrogen_Index"].notna()) & (pka_numeric > 9.5), "2° amine w pKa > 9.5"] = -2
    
#     return df

# def step8_3_amine_with_pka_gt_9_5(df):
#     # Step 8: 3° amine with pKa > 9.5 (Score -2)
#     df["3° amine w pKa > 9.5"] = 0

#     # Ensure pKa_25 is numeric, coercing errors
#     pka_numeric = pd.to_numeric(df["pKa_25"], errors='coerce')

#     # Apply logic for tertiary amines
#     df.loc[(df["Tertiary_Nitrogen_Index"].notna()) & (pka_numeric > 9.5), "3° amine w pKa > 9.5"] = -2
    
#     return df

# def step9_neighbors_with_steric_hindrance(df):
#     # Step 9: Neighbors with steric hinderance / clash to N (Score -1)
#     def is_bulky_substituent(atom):
#         """Check if this atom or its substituents form a bulky group"""
#         symbol = atom.GetSymbol()

#         # CF3 group
#         if symbol == "C":
#             fluorine_count = sum(1 for nbr in atom.GetNeighbors() if nbr.GetSymbol() == "F")
#             if fluorine_count >= 3:
#                 return True

#         # Sulfonyl / Sulfonamide
#         if symbol == "S":
#             oxygens = sum(1 for nbr in atom.GetNeighbors() if nbr.GetSymbol() == "O")
#             if oxygens >= 2:
#                 return True

#         return False

#     def has_aromatic_substituent(atom, exclude_idx):
#         """Check if this atom is attached to an aromatic ring (phenyl-like)"""
#         for nbr in atom.GetNeighbors():
#             if nbr.GetIdx() != exclude_idx and nbr.GetIsAromatic():
#                 return True
#         return False

#     def check_steric_hindrance(mol, n_index):
#         if n_index == -1 or n_index is None:
#             return 0

#         try:
#             n_atom = mol.GetAtomWithIdx(int(n_index))
#         except:
#             return 0

#         # ✅ Rule 1: If nitrogen itself is in a ring → return 0
#         if n_atom.IsInRing():
#             return 0

#         # Level-1 neighbors of N
#         level1_neighbors = [a for a in n_atom.GetNeighbors()]

#         for level1 in level1_neighbors:
#             # Level-2 neighbors (excluding N)
#             level2_neighbors = [a for a in level1.GetNeighbors() if a.GetIdx() != n_atom.GetIdx()]

#             for level2 in level2_neighbors:
#                 # ✅ Rule 2: Skip if level-2 atom is in a ring
#                 if level2.IsInRing():
#                     continue

#                 # ✅ Check for aromatic substituent on level-2 (phenyl)
#                 if has_aromatic_substituent(level2, exclude_idx=level1.GetIdx()):
#                     return -1

#                 # ✅ Check if level-2 atom itself is bulky
#                 if is_bulky_substituent(level2):
#                     return -1

#                 # ✅ Check for alkyl chain: If level-2 is carbon and has any extra carbon neighbor
#                 if level2.GetSymbol() == "C":
#                     extra_carbons = [nbr for nbr in level2.GetNeighbors() if nbr.GetSymbol() == "C" and nbr.GetIdx() != level1.GetIdx()]
#                     if len(extra_carbons) >= 1:  # even 1 extra carbon means bulky
#                         return -1

#                 # ✅ Check branching (tert-butyl-like)
#                 if level2.GetSymbol() == "C":
#                     carbon_neighbors = sum(1 for nbr in level2.GetNeighbors() if nbr.GetSymbol() == "C" and nbr.GetIdx() != level1.GetIdx())
#                     if carbon_neighbors >= 2:
#                         return -1

#                 # ✅ Check for small alkyl groups (methyl/ethyl/propyl)
#                 if level2.GetSymbol() == "C":
#                     hydrogens = level2.GetTotalNumHs()
#                     if hydrogens in [2, 3]:  # CH2 or CH3
#                         return -1

#         return 0

#     # Apply logic to DataFrame
#     results = []
#     for _, row in df.iterrows():
#         mol = Chem.MolFromSmiles(row['SMILES'])
#         steric_flag = 0

#         # Check secondary nitrogen
#         if pd.notna(row['Secondary_Nitrogen_Index']) and row['Secondary_Nitrogen_Index'] != -1:
#             steric_flag = check_steric_hindrance(mol, row['Secondary_Nitrogen_Index'])

#         # If still 0, check tertiary nitrogen
#         if steric_flag == 0 and pd.notna(row['Tertiary_Nitrogen_Index']) and row['Tertiary_Nitrogen_Index'] != -1:
#             steric_flag = check_steric_hindrance(mol, row['Tertiary_Nitrogen_Index'])

#         results.append(steric_flag)

#     # Add column
#     df['Steric hindrance next to N'] = results
#     return df

# def step10_nitrogen_part_of_guanidine(df):
#     # Step 10: Nitrogen is part of Guanidine functionality (Score -1)
#     # Define guanidine SMARTS pattern: N=C(N)N
#     guanidine_smarts = "NC(=N)N"
#     guanidine_pattern = Chem.MolFromSmarts(guanidine_smarts)

#     # Create a new column for the result
#     df["N is part of guanidine"] = 0

#     for i, row in df.iterrows():
#         smiles = row["SMILES"]
#         n_index_str = row["Nitrogen_Index"]

#         # Validate index
#         if pd.isna(n_index_str) or not str(n_index_str).strip():
#             continue

#         try:
#             mol = Chem.MolFromSmiles(smiles)
#             if mol is None:
#                 continue

#             # Convert Nitrogen_Index to integer (if it's string)
#             n_index = int(float(n_index_str))

#             # Check if atom index exists
#             if n_index >= mol.GetNumAtoms():
#                 continue

#             # Find all matches for guanidine in the molecule
#             matches = mol.GetSubstructMatches(guanidine_pattern)

#             # Check if the given nitrogen index is part of any match
#             for match in matches:
#                 if n_index in match:
#                     df.at[i, "N is part of guanidine"] = -1
#                     break
#         except Exception as e:
#             print(f"Error processing row {i}: {e}")
    
#     return df

# def step11_amide_nitrogen_part_of_resonating_ring(df):
#     # Step 11: amide nitrogen is part of resonating (aromatic) ring (Score -1)
#     def is_amide_n_in_resonating_ring(smiles, n_index_str):
#         if pd.isna(smiles) or pd.isna(n_index_str) or not str(n_index_str).strip():
#             return 0
#         try:
#             n_index = int(float(n_index_str))
#             mol = Chem.MolFromSmiles(smiles)
#             if mol is None:
#                 return 0
            
#             n_atom = mol.GetAtomWithIdx(n_index)
#             if n_atom.GetSymbol() != 'N':
#                 return 0

#             # Check if nitrogen is in a ring
#             if not n_atom.IsInRing():
#                 return 0

#             # Check if it's an amide nitrogen:
#             # Amide nitrogen is attached to a carbon that has a double bond with oxygen
#             for nbr in n_atom.GetNeighbors():
#                 if nbr.GetSymbol() == 'C':
#                     for bond in nbr.GetBonds():
#                         if bond.GetBeginAtom().GetIdx() == nbr.GetIdx() or bond.GetEndAtom().GetIdx() == nbr.GetIdx():
#                             other_atom = bond.GetOtherAtom(nbr)
#                             if other_atom.GetSymbol() == 'O' and bond.GetBondType().name == 'DOUBLE':
#                                 return -1
#             return 0
#         except:
#             return 0

#     # Apply function
#     df['N is part of resonating (aromatic) ring'] = df.apply(lambda row: is_amide_n_in_resonating_ring(row['SMILES'], row['Nitrogen_Index']), axis=1)
#     return df

# def step12_nitrogen_part_of_amides_ureas_etc(df):
#     # Step 12: Nitrogen is part of Amides, Ureas, Carbamates, and Related Compounds (Score -3)
#     # Define SMARTS patterns for amide-like functionalities
#     patterns = [
#         Chem.MolFromSmarts("C(=O)N"),       # Amides (open-chain and cyclic, SMARTS works for both)
#         Chem.MolFromSmarts("NC(=O)N"),      # Ureas
#         Chem.MolFromSmarts("OC(=O)N"),      # Carbamates
#         Chem.MolFromSmarts("SC(=O)N"),      # Thiocarbamates
#         Chem.MolFromSmarts("NC(=S)N"),      # Thioureas
#         Chem.MolFromSmarts("C1(=O)NCC1"),   # Simple lactam (cyclic amide) – but better to rely on generic C(=O)N match
#     ]
#     # Function to check if nitrogen belongs to these functionalities
#     def check_amide_type(smiles, nitrogen_index_str):
#         if pd.isna(smiles) or pd.isna(nitrogen_index_str) or not str(nitrogen_index_str).strip():
#             return 0
#         try:
#             nitrogen_index = int(float(nitrogen_index_str))
#             mol = Chem.MolFromSmiles(smiles)
#             if mol is None or not (0 <= nitrogen_index < mol.GetNumAtoms()):
#                 return 0
#             atom = mol.GetAtomWithIdx(nitrogen_index)
#             if atom.GetSymbol() != 'N':
#                 return 0
#             for patt in patterns:
#                 matches = mol.GetSubstructMatches(patt)
#                 for match in matches:
#                     if nitrogen_index in match:
#                         return -3
#             return 0
#         except (ValueError, TypeError, RuntimeError):
#             return 0

#     # Apply function row-wise
#     df['N is part of amide, urea, carbamates and related functionality'] = df.apply(
#         lambda row: check_amide_type(row.get('SMILES'), row.get('Nitrogen_Index')),
#         axis=1
#     )
#     return df

# def step13_n_part_of_sulfonamides(df):
#     # Step 13: N is part of Sulfonamides (Score -4)
#     # Strict sulfonamide SMARTS
#     SULF_SMARTS = "[SX4](=O)(=O)[NX3]"
#     sulf_pattern = Chem.MolFromSmarts(SULF_SMARTS)

#     def parse_indices(indices_str):
#         """Convert string of indices like '1, 2, 3' into list of integers."""
#         if pd.isna(indices_str) or not str(indices_str).strip():
#             return []
#         return [int(x.strip()) for x in re.split(r'[,\s]+', str(indices_str)) if x.strip().isdigit()]

#     def score_sulfonamide(smiles, raw_indices):
#         if pd.isna(smiles) or not smiles.strip():
#             return 0
#         mol = Chem.MolFromSmiles(smiles)
#         if mol is None:
#             return 0

#         # Quick check: if no sulfur, return 0
#         if not any(atom.GetSymbol() == 'S' for atom in mol.GetAtoms()):
#             return 0

#         # Normalize nitrogen indices
#         norm_indices = []
#         n_atoms = mol.GetNumAtoms()
#         for idx in parse_indices(raw_indices):
#             if 0 <= idx < n_atoms:
#                 norm_indices.append(idx)
#             elif 1 <= idx <= n_atoms:  # If 1-based index
#                 norm_indices.append(idx - 1)

#         # Check matches
#         matches = mol.GetSubstructMatches(sulf_pattern)

#         if not matches:
#             return 0

#         # Collect nitrogen indices from matches
#         sulfonamide_N = set()
#         for match in matches:
#             for atom_idx in match:
#                 if mol.GetAtomWithIdx(atom_idx).GetSymbol() == 'N':
#                     sulfonamide_N.add(atom_idx)

#         result = -4 if any(idx in sulfonamide_N for idx in norm_indices) else 0
#         return result

#     df['N is part of Sulfonamides'] = df.apply(
#         lambda r: score_sulfonamide(r['SMILES'], r['Nitrogen_Index']),
#         axis=1
#     )
#     return df

# def step14_activating_tertiary_amines_with_ch2_aryl(df):
#     # Step 14: Activating: Tertiary amines with −CH2−aryl moiety (Score +2)
#     def check_ch2_aryl(smiles, tertiary_n_idx_str):
#         tertiary_n_idx = -1
#         if pd.notna(tertiary_n_idx_str) and str(tertiary_n_idx_str).strip():
#             try:
#                 tertiary_n_idx = int(float(tertiary_n_idx_str))
#             except (ValueError, TypeError):
#                 tertiary_n_idx = -1

#         try:
#             mol = Chem.MolFromSmiles(smiles)
#             if mol is None:
#                 return 0
            
#             # Ensure the index is valid
#             atoms = mol.GetAtoms()
#             if tertiary_n_idx < 0 or tertiary_n_idx >= len(atoms):
#                 return 0
            
#             nitrogen = atoms[tertiary_n_idx]
#             if nitrogen.GetAtomicNum() != 7:  # Check if it's nitrogen
#                 return 0
            
#             # For each neighbor of the nitrogen
#             for nbr in nitrogen.GetNeighbors():
#                 if nbr.GetAtomicNum() == 6:  # Carbon neighbor
#                     # Check if it's CH2 (two hydrogens and bonded to N and another carbon)
#                     if nbr.GetDegree() == 3:  # N + 2 other bonds
#                         h_count = sum(1 for x in nbr.GetNeighbors() if x.GetAtomicNum() == 1)
#                         if h_count == 2:  # CH2 group
#                             # Now check if the other neighbor (not N) is aromatic carbon
#                             for next_nbr in nbr.GetNeighbors():
#                                 if next_nbr.GetIdx() != tertiary_n_idx and next_nbr.GetAtomicNum() == 6:
#                                     if next_nbr.GetIsAromatic():
#                                         return 2  # Found CH2 connected to aromatic ring
#             return 0
#         except:
#             return 0

#     # Apply function to each row
#     df["Tertiary amines with −CH2−aryl moiety"] = df.apply(
#         lambda row: check_ch2_aryl(row.get("SMILES"), row.get("Tertiary_Nitrogen_Index")), axis=1
#     )

#     # Replace 2 with +2 as string (as in original)
#     df["Tertiary amines with −CH2−aryl moiety"] = df["Tertiary amines with −CH2−aryl moiety"].replace({2: "+2"})
#     return df

# def step15_activating_tertiary_amines_with_aromatic_dialkyl(df):
#     # Step 15: Activating: Tertiary amines with aromatic dialkyl (+1)
#     # Create a new column with default value 0
#     df["Tertiary amines with aromatic dialkyl moiety"] = 0

#     # Iterate through rows
#     for index, row in df.iterrows():
#         smiles = row["SMILES"]
#         t_nitrogen_index = row["Tertiary_Nitrogen_Index"]
        
#         if pd.isna(smiles) or pd.isna(t_nitrogen_index):
#             continue
        
#         try:
#             t_nitrogen_index = int(t_nitrogen_index)
#         except ValueError:
#             continue
        
#         mol = Chem.MolFromSmiles(smiles)
#         if mol is None or t_nitrogen_index >= mol.GetNumAtoms():
#             continue
        
#         atom = mol.GetAtomWithIdx(t_nitrogen_index)
        
#         if atom.GetSymbol() != "N" or atom.GetDegree() != 3:
#             continue
        
#         neighbors = atom.GetNeighbors()
        
#         aromatic_count = 0
#         alkyl_count = 0
        
#         for nbr in neighbors:
#             if nbr.GetSymbol() == "C":
#                 if nbr.GetIsAromatic():
#                     aromatic_count += 1
#                 else:
#                     alkyl_count += 1
        
#         # Check for aromatic dialkyl condition: 1 aromatic carbon + 2 alkyl carbons
#         if aromatic_count == 1 and alkyl_count == 2:
#             df.at[index, "Tertiary amines with aromatic dialkyl moiety"] = "+1"
    
#     return df

# def step16_activating_tertiary_amines_with_nitro_group(df):
#     # Step 16: Activating: Tertiary amines with nitro group (Score +2)
#     # Initialize the new column with 0
#     df['Tertiary amines with nitro group'] = 0

#     # Define nitro group SMARTS
#     nitro_smarts = Chem.MolFromSmarts('[NX3](=O)=O')

#     for idx, row in df.iterrows():
#         smiles = row['SMILES']
#         tertiary_n_indices = str(row['Tertiary_Nitrogen_Index']).split(';')  # In case multiple indices are separated by ;
        
#         mol = Chem.MolFromSmiles(smiles)
#         if mol is None:
#             continue  # Skip invalid SMILES
        
#         for n_idx in tertiary_n_indices:
#             if n_idx.strip() == '' or n_idx.strip() == '-4':
#                 continue  # Skip empty or invalid entries
            
#             try:
#                 n_idx = int(n_idx)
#             except ValueError:
#                 continue
            
#             atom = mol.GetAtomWithIdx(n_idx)
#             if atom.GetSymbol() == 'N':  # Confirm it's a nitrogen
#                 # Check neighbors for nitro group attachment
#                 for nbr in atom.GetNeighbors():
#                     if nbr.GetSymbol() == 'N':
#                         continue
#                 # Check if nitro group exists in the molecule
#                 nitro_matches = mol.GetSubstructMatches(nitro_smarts)
#                 # Check if this nitrogen is directly bonded to a nitro nitrogen
#                 connected_to_nitro = False
#                 for match in nitro_matches:
#                     if n_idx in match:
#                         connected_to_nitro = True
#                         break
                
#                 if connected_to_nitro:
#                     df.at[idx, 'Tertiary amines with nitro group'] = '+2'
#                     break
    
#     return df

# def step17_secondary_amines_attached_with_ewg(df):
#     # Step 17: Secondary amines attached with electron withdrawing groups (Score -5)
#     # Define SMARTS patterns
#     pattern_CO_NH_CO = Chem.MolFromSmarts('[CX3](=O)N[CX3](=O)')   # CO-NH-CO
#     pattern_SO2_NH_SO2 = Chem.MolFromSmarts('[SX4](=O)(=O)N[SX4](=O)(=O)')  # SO2-NH-SO2
#     pattern_CO_NH_SO2 = Chem.MolFromSmarts('[CX3](=O)N[SX4](=O)(=O)')       # CO-NH-SO2

#     results = []

#     for i, row in df.iterrows():
#         smiles = row['SMILES']
#         sec_indices = str(row['Secondary_Nitrogen_Index']).split(',')
#         mol = Chem.MolFromSmiles(smiles)
        
#         if mol is None:
#             results.append(0)
#             continue
        
#         flag = 0
#         for idx in sec_indices:
#             idx = idx.strip()
#             if not idx.replace('.', '', 1).isdigit():
#                 continue
#             idx = int(float(idx))  # Handle floats like 4.0
#             if idx >= mol.GetNumAtoms():
#                 continue
            
#             # Get matches for all patterns
#             matches_CO = mol.GetSubstructMatches(pattern_CO_NH_CO)
#             matches_SO2 = mol.GetSubstructMatches(pattern_SO2_NH_SO2)
#             matches_CO_SO2 = mol.GetSubstructMatches(pattern_CO_NH_SO2)
            
#             # Check if index is part of any match
#             for match in matches_CO + matches_SO2 + matches_CO_SO2:
#                 if idx in match:
#                     flag = -5
#                     break
#             if flag == -5:
#                 break
        
#         results.append(flag)

#     df['Secondary amines with EWG'] = results
#     return df

# def step18_final_score_and_likelihood(df):
#     # Step 18: Final: calculating score and reporting likelihood
#     # Identify columns from 'Tertiary_Nitrogen_Present' to 'Secondary amines with EWG'
#     start_col = 'Tertiary_Nitrogen_Present'
#     end_col = 'Secondary amines with EWG'
#     cols_to_sum = df.loc[:, start_col:end_col].columns

#     # Convert values like '+2' to numeric
#     df[cols_to_sum] = df[cols_to_sum].map(lambda x: float(str(x).replace('+', '')) if pd.notna(x) else 0)

#     # Compute Score
#     df['Score'] = df[cols_to_sum].sum(axis=1)

#     # Classify Likelihood
#     def classify_likelihood(score):
#         if score >= -1:
#             return 'Very likely'
#         elif score in [-2, -3]:
#             return 'Likely'
#         elif score in [-4, -5]:
#             return 'Less likely'
#         else:
#             return 'Unlikely'

#     df['Likelihood'] = df['Score'].apply(classify_likelihood)

#     # Reorder columns: insert Score and Likelihood after pKa_25 and before Nitrogen_Index
#     cols = list(df.columns)

#     # Remove existing Score and Likelihood from the list (to avoid duplicates)
#     cols = [c for c in cols if c not in ['Score', 'Likelihood']]

#     insert_pos = cols.index('Nitrogen_Index')  # position before Nitrogen_Index
#     cols.insert(insert_pos, 'Likelihood')
#     cols.insert(insert_pos, 'Score')

#     # Reorder DataFrame
#     df = df[cols]
#     return df


# def step19_visualize_nitrogen_centers(df):
#     """
#     Generate base64 encoded images with atom indices for visualization.
#     This adds a 'molecule_image_base64' column to the DataFrame.
#     """
#     try:
#         from rdkit.Chem.Draw import rdMolDraw2D
        
#         # Settings
#         img_size = (350, 350)
#         images = []
        
#         print("Generating molecular visualizations with atom indices...")
        
#         for idx, row in df.iterrows():
#             try:
#                 smiles = row.get("SMILES", "")
#                 if pd.isna(smiles) or not str(smiles).strip():
#                     images.append(None)
#                     continue
                
#                 mol = Chem.MolFromSmiles(str(smiles))
#                 if mol is None:
#                     images.append(None)
#                     continue
                
#                 # Compute 2D coordinates
#                 Chem.rdDepictor.Compute2DCoords(mol)
                
#                 # Create drawer
#                 drawer = rdMolDraw2D.MolDraw2DCairo(img_size[0], img_size[1])
#                 opts = drawer.drawOptions()
#                 opts.addAtomIndices = True  # Show atom indices
                
#                 # Highlight nitrogen atoms if available
#                 highlight_atoms = []
#                 nitrogen_indices = row.get("Nitrogen_Index", "")
#                 if pd.notna(nitrogen_indices) and str(nitrogen_indices).strip():
#                     try:
#                         indices = [int(float(x.strip())) for x in str(nitrogen_indices).split(',') if x.strip()]
#                         highlight_atoms = [i for i in indices if 0 <= i < mol.GetNumAtoms()]
#                     except:
#                         pass  # Continue without highlighting if parsing fails
                
#                 # Draw molecule
#                 if highlight_atoms:
#                     drawer.DrawMolecule(mol, highlightAtoms=highlight_atoms)
#                 else:
#                     drawer.DrawMolecule(mol)
                
#                 drawer.FinishDrawing()
                
#                 # Convert to base64
#                 img_b64 = base64.b64encode(drawer.GetDrawingText()).decode('utf-8')
#                 images.append(img_b64)
                
#             except Exception as e:
#                 print(f"Error generating image for row {idx}: {e}")
#                 images.append(None)
        
#         # Add the base64 images as a new column
#         df['molecule_image_base64'] = images
        
#         successful_images = sum(1 for img in images if img is not None)
#         print(f"Generated {successful_images}/{len(df)} molecular visualizations")
        
#     except ImportError as e:
#         print(f"Warning: Could not import rdMolDraw2D for visualization: {e}")
#         df['molecule_image_base64'] = [None] * len(df)
#     except Exception as e:
#         print(f"Error in visualization step: {e}")
#         df['molecule_image_base64'] = [None] * len(df)
    
#     return df
#     """
#     Generate base64 encoded images with atom indices for visualization.
#     This adds a 'molecule_image_base64' column to the DataFrame.
#     """
#     try:
#         from rdkit.Chem.Draw import rdMolDraw2D
        
#         # Settings
#         img_size = (350, 350)
#         images = []
        
#         print("Generating molecular visualizations with atom indices...")
        
#         for idx, row in df.iterrows():
#             try:
#                 smiles = row.get("SMILES", "")
#                 if pd.isna(smiles) or not str(smiles).strip():
#                     images.append(None)
#                     continue
                
#                 mol = Chem.MolFromSmiles(str(smiles))
#                 if mol is None:
#                     images.append(None)
#                     continue
                
#                 # Compute 2D coordinates
#                 Chem.rdDepictor.Compute2DCoords(mol)
                
#                 # Create drawer
#                 drawer = rdMolDraw2D.MolDraw2DCairo(img_size[0], img_size[1])
#                 opts = drawer.drawOptions()
#                 opts.addAtomIndices = True  # Show atom indices
                
#                 # Highlight nitrogen atoms if available
#                 highlight_atoms = []
#                 nitrogen_indices = row.get("Nitrogen_Index", "")
#                 if pd.notna(nitrogen_indices) and str(nitrogen_indices).strip():
#                     try:
#                         indices = [int(float(x.strip())) for x in str(nitrogen_indices).split(',') if x.strip()]
#                         highlight_atoms = [i for i in indices if 0 <= i < mol.GetNumAtoms()]
#                     except:
#                         pass  # Continue without highlighting if parsing fails
                
#                 # Draw molecule
#                 if highlight_atoms:
#                     drawer.DrawMolecule(mol, highlightAtoms=highlight_atoms)
#                 else:
#                     drawer.DrawMolecule(mol)
                
#                 drawer.FinishDrawing()
                
#                 # Convert to base64 and add the data URI prefix
#                 img_b64 = base64.b64encode(drawer.GetDrawingText()).decode('utf-8')
#                 # images.append(f"data:image/svg+xml;base64,{img_b64}")
                
#             except Exception as e:
#                 print(f"Error generating image for row {idx}: {e}")
#                 images.append(None)
        
#         # Add the base64 images as a new column
#         df['molecule_image_base64'] = images
        
#         successful_images = sum(1 for img in images if img is not None)
#         print(f"Generated {successful_images}/{len(df)} molecular visualizations")
        
#     except ImportError as e:
#         print(f"Warning: Could not import rdMolDraw2D for visualization: {e}")
#         df['molecule_image_base64'] = [None] * len(df)
#     except Exception as e:
#         print(f"Error in visualization step: {e}")
#         df['molecule_image_base64'] = [None] * len(df)
    
#     return df
    

# def process_rule_based(input_path, output_path):
#     # Read input as strings to avoid float issues
#     df = pd.read_csv(input_path, dtype=str)
    
#     # Chain all steps in memory
#     df = step1_identify_nitrogens(df)
#     df = step3_identify_tertiary_nitrogens(df)
#     df = step4_identify_tertiary_nh_with_bulky_groups(df)
#     df = step5_aromatic_dialkyl_3_amine_w_ewg(df)
#     df = step6_nitrosation_centers_other_than_n(df)
#     df = step7_2_amine_with_pka_gt_9_5(df)
#     df = step8_3_amine_with_pka_gt_9_5(df)
#     df = step9_neighbors_with_steric_hindrance(df)
#     df = step10_nitrogen_part_of_guanidine(df)
#     df = step11_amide_nitrogen_part_of_resonating_ring(df)
#     df = step12_nitrogen_part_of_amides_ureas_etc(df)
#     df = step13_n_part_of_sulfonamides(df)
#     df = step14_activating_tertiary_amines_with_ch2_aryl(df)
#     df = step15_activating_tertiary_amines_with_aromatic_dialkyl(df)
#     df = step16_activating_tertiary_amines_with_nitro_group(df)
#     df = step17_secondary_amines_attached_with_ewg(df)
#     df = step18_final_score_and_likelihood(df)
#     df = step19_visualize_nitrogen_centers(df)
    
#     # Save final CSV
#     df.to_csv(output_path, index=False)
#     print(f"✅ Processing complete. Final file saved as {output_path}")

# if __name__ == "__main__":
#     parser = argparse.ArgumentParser(description="Rule-based processing for nitrosation analysis.")
#     parser.add_argument("--input", default="surfactants_for_deck.csv", help="Input CSV file path")
#     parser.add_argument("--output", default="01_final_score.csv", help="Output CSV file path")
#     args = parser.parse_args()
    
#     process_rule_based(args.input, args.output)


import argparse
import re
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D  
import base64

def step1_identify_nitrogens(df):
    # Step 1: Index Nitrogens
    if "Nitrogen_Index" not in df.columns:
        expanded = []
        for _, row in df.iterrows():
            smi = row.get("SMILES")
            if pd.isna(smi) or str(smi).strip() == "":
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            for atom in mol.GetAtoms():
                if atom.GetSymbol() == "N":
                    newrow = row.to_dict().copy()
                    newrow["Nitrogen_Index"] = str(int(atom.GetIdx()))
                    expanded.append(newrow)
        df = pd.DataFrame(expanded)

    # Now annotate each row: place the Nitrogen index (if that index is secondary or tertiary)
    sec_col = []
    ter_col = []
    normalized_nit_col = []  # normalized Nitrogen_Index strings (guaranteed integer strings or empty)

    for _, row in df.iterrows():
        smi = row.get("SMILES")
        nit_val = row.get("Nitrogen_Index")

        # defaults (use empty strings to avoid float/NaN)
        sec_val = ""
        ter_val = ""
        normalized_nit = ""

        if pd.isna(smi) or pd.isna(nit_val):
            sec_col.append(sec_val)
            ter_col.append(ter_val)
            normalized_nit_col.append(normalized_nit)
            continue

        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            sec_col.append(sec_val)
            ter_col.append(ter_val)
            normalized_nit_col.append(normalized_nit)
            continue

        # nit_val might be "12" or "12,13" etc. Normalize into integer indices.
        parts = [p.strip() for p in str(nit_val).split(",") if p.strip() != ""]
        idxs = []
        for p in parts:
            try:
                # int(float(...)) is robust if someone accidentally has "12.0"
                idx = int(float(p))
                idxs.append(idx)
            except Exception:
                # skip malformed parts
                continue

        # save normalized Nitrogen_Index as comma-joined integers (or empty string)
        normalized_nit = ",".join(map(str, idxs)) if idxs else ""
        normalized_nit_col.append(normalized_nit)

        sec_hits = []
        ter_hits = []
        for idx in idxs:
            if idx < 0 or idx >= mol.GetNumAtoms():
                continue
            atom = mol.GetAtomWithIdx(idx)
            if atom.GetSymbol() != "N":
                continue
            degree = atom.GetDegree()  # heavy-atom neighbor count
            if degree == 2:
                sec_hits.append(str(idx))   # store as plain integer-string
            elif degree == 3:
                ter_hits.append(str(idx))

        sec_val = ",".join(sec_hits) if sec_hits else ""
        ter_val = ",".join(ter_hits) if ter_hits else ""

        sec_col.append(sec_val)
        ter_col.append(ter_val)

    # assign the string columns (no floats possible)
    df["Nitrogen_Index"] = normalized_nit_col
    df["Secondary_Nitrogen_Index"] = sec_col
    df["Tertiary_Nitrogen_Index"] = ter_col

    # ensure no literal "nan" strings
    df[["Nitrogen_Index", "Secondary_Nitrogen_Index", "Tertiary_Nitrogen_Index"]] = \
        df[["Nitrogen_Index", "Secondary_Nitrogen_Index", "Tertiary_Nitrogen_Index"]].fillna("")
    
    return df

def step3_identify_tertiary_nitrogens(df):
    # Step 3: Identify tertiary nitrogens (Score -4)
    tertiary_status_list = []

    for _, row in df.iterrows():
        smi = row.get('SMILES')
        n_idx_str = row.get('Nitrogen_Index')
        score = 0
        
        if pd.notna(smi) and pd.notna(n_idx_str) and str(n_idx_str).strip():
            try:
                idx = int(float(n_idx_str))
                mol = Chem.MolFromSmiles(smi)
                if mol and 0 <= idx < mol.GetNumAtoms():
                    atom = mol.GetAtomWithIdx(idx)
                    
                    # Count heavy atom neighbors
                    heavy_neighbors = sum(1 for nbr in atom.GetNeighbors() if nbr.GetSymbol() != 'H')
                    if heavy_neighbors == 3:
                        score = -4
            except (ValueError, TypeError, RuntimeError):
                pass  # Keep score at 0 if conversion or RDKit fails
        
        tertiary_status_list.append(score)

    df['Tertiary_Nitrogen_Present'] = tertiary_status_list
    return df

def step4_identify_tertiary_nh_with_bulky_groups(df):
    # Step 4: Identify tertiary NH with bulky groups attached to NH directly (Score -1)
    def is_tertiary(atom):
        return atom.GetDegree() == 3 and atom.GetTotalNumHs() == 0

    def get_substituent_size(n_atom, exclude_idx):
        """Count heavy atoms in a substituent excluding the nitrogen atom."""
        visited = set()
        stack = [exclude_idx]
        count = 0
        while stack:
            idx = stack.pop()
            if idx in visited:
                continue
            visited.add(idx)
            atom = n_atom.GetOwningMol().GetAtomWithIdx(idx)
            if atom.GetAtomicNum() > 1:  # heavy atom
                count += 1
            for nbr in atom.GetNeighbors():
                if nbr.GetIdx() not in visited and nbr.GetIdx() != n_atom.GetIdx():
                    stack.append(nbr.GetIdx())
        return count

    def is_bulky(n_atom):
        for nbr in n_atom.GetNeighbors():
            size = get_substituent_size(n_atom, nbr.GetIdx())
            if size > 2:  # larger than ethyl
                return True
        return False

    results = []
    for _, row in df.iterrows():
        smi = row['SMILES']
        n_idx_str = row.get('Nitrogen_Index')
        
        new_row = row.to_dict()
        new_row['3° NH w bulky functional group'] = 0

        if pd.notna(smi) and pd.notna(n_idx_str) and str(n_idx_str).strip():
            try:
                idx = int(float(n_idx_str))
                mol = Chem.MolFromSmiles(smi)
                
                if mol and 0 <= idx < mol.GetNumAtoms():
                    n_atom = mol.GetAtomWithIdx(idx)
                    
                    if is_tertiary(n_atom) and is_bulky(n_atom):
                        new_row['3° NH w bulky functional group'] = -1
            except (ValueError, TypeError, RuntimeError):
                pass # keep 0
        
        results.append(new_row)

    df = pd.DataFrame(results)
    return df

def step5_aromatic_dialkyl_3_amine_w_ewg(df):
    # Step 5: Aromatic dialkyl 3° amine w EWG (Score -1)
    # Function to check if an atom is part of an alkyl group (non-aromatic carbon chain)
    def is_alkyl(atom):
        return atom.GetSymbol() == 'C' and not atom.GetIsAromatic()

    # Function to get atoms in an aromatic ring connected to a given atom
    def get_aromatic_ring(atom):
        mol = atom.GetOwningMol()
        ring_info = mol.GetRingInfo()
        for ring in ring_info.AtomRings():
            if atom.GetIdx() in ring:
                if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                    return ring
        return []

    # Function to check for strong electron withdrawing groups on a ring
    def has_electron_withdrawing_group(mol, ring_atoms):
        ew_patterns = {
            "Nitro": Chem.MolFromSmarts("[N+](=O)[O-]"),          # –NO2
            "Cyano": Chem.MolFromSmarts("C#N"),                   # –CN
            "Carbonyl": Chem.MolFromSmarts("C(=O)[#6,#1]"),       # Carbonyl general (C=O attached to C or H)
            "Aldehyde": Chem.MolFromSmarts("[CX3H1](=O)[#6]"),    # –CHO
            "CarboxylicAcid": Chem.MolFromSmarts("C(=O)[OH]"),    # –COOH
            "Ester": Chem.MolFromSmarts("C(=O)O[#6]"),            # –COOR
            "Sulfonyl": Chem.MolFromSmarts("S(=O)(=O)[OH,#6]"),   # –SO3H or sulfone derivatives
            "Trifluoromethyl": Chem.MolFromSmarts("C(F)(F)F")     # –CF3
        }

        matched_groups = []
        for atom_idx in ring_atoms:
            atom = mol.GetAtomWithIdx(atom_idx)
            for nbr in atom.GetNeighbors():
                if nbr.GetIdx() not in ring_atoms:  # substituent attached to ring
                    for name, patt in ew_patterns.items():
                        if mol.HasSubstructMatch(patt):
                            matched_groups.append(name)

        return list(set(matched_groups)) if matched_groups else None

    # Prepare output list
    results = []

    for _, row in df.iterrows():
        smi = row['SMILES']
        n_idx_val = row['Tertiary_Nitrogen_Index']

        # ✅ Check if SMILES or Tertiary_Nitrogen_Index is NaN or invalid
        if pd.isna(smi) or pd.isna(n_idx_val):
            row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
            results.append(row)
            continue

        try:
            n_idx = int(n_idx_val)  # Ensure it's an integer
        except (ValueError, TypeError):
            row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
            results.append(row)
            continue

        mol = Chem.MolFromSmiles(smi)
        if mol is None or n_idx >= mol.GetNumAtoms():
            row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
            results.append(row)
            continue

        nitrogen = mol.GetAtomWithIdx(n_idx)

        # Check if nitrogen is tertiary (3 substituents)
        neighbors = nitrogen.GetNeighbors()
        if len(neighbors) != 3:
            row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
            results.append(row)
            continue

        # Classify substituents
        alkyl_count = 0
        aromatic_ring_found = False
        ring_atoms = []

        for nbr in neighbors:
            if is_alkyl(nbr):
                alkyl_count += 1
            elif nbr.GetIsAromatic():
                aromatic_ring_found = True
                ring_atoms = get_aromatic_ring(nbr)

        if alkyl_count >= 2 and aromatic_ring_found and ring_atoms:
            ewg_list = has_electron_withdrawing_group(mol, ring_atoms)
            if ewg_list:
                row['Aromatic dialkyl 3° amine w EWG on ring'] = -1
            else:
                row['Aromatic dialkyl 3° amine w EWG on ring'] = 0
        else:
            row['Aromatic dialkyl 3° amine w EWG on ring'] = 0

        results.append(row)

    df = pd.DataFrame(results)
    return df

def step6_nitrosation_centers_other_than_n(df):
    # Step 6: Nitrosation centers other than N responsible for O-, C-, S-Nitrosation (Score -1)
    # Define SMARTS patterns for functional groups
    patterns = {
        "phenolic_oh": Chem.MolFromSmarts("[OX2H][c]"),  # -OH attached to aromatic carbon
        "aliphatic_oh": Chem.MolFromSmarts("[CX4][OX2H]"),  # alcohol
        "sulfonamide": Chem.MolFromSmarts("[$([SX4](=O)(=O)[NX3H2,NX3H,NX3])]"),  # sulfonamide
        "thiol": Chem.MolFromSmarts("[SX2H]"),  # thiol
        "aliphatic_carbon": Chem.MolFromSmarts("[CX4;!R]"),  # aliphatic carbon (not in ring)
        "primary_aromatic_amine": Chem.MolFromSmarts("[NX3H2][c]")  # primary amine attached to aromatic carbon
    }

    # Initialize new column
    df["reaction_centers_other_than_N"] = 0

    # Process each SMILES
    for i, smi in enumerate(df["SMILES"]):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue  # skip invalid SMILES
        
        found = False
        for name, patt in patterns.items():
            if mol.HasSubstructMatch(patt):
                found = True
                break
        
        if found:
            df.at[i, "reaction_centers_other_than_N"] = -1
    
    return df

def step7_2_amine_with_pka_gt_9_5(df):
    # Step 7: 2° amine with pKa > 9.5 (Score -2)
    # Initialize new columns with default value 0
    df["2° amine w pKa > 9.5"] = 0

    # Ensure pKa_25 is numeric, coercing errors
    pka_numeric = pd.to_numeric(df["pKa_25"], errors='coerce')

    # Apply logic for secondary amines
    df.loc[(df["Secondary_Nitrogen_Index"].notna()) & (pka_numeric > 9.5), "2° amine w pKa > 9.5"] = -2
    
    return df

def step8_3_amine_with_pka_gt_9_5(df):
    # Step 8: 3° amine with pKa > 9.5 (Score -2)
    df["3° amine w pKa > 9.5"] = 0

    # Ensure pKa_25 is numeric, coercing errors
    pka_numeric = pd.to_numeric(df["pKa_25"], errors='coerce')

    # Apply logic for tertiary amines
    df.loc[(df["Tertiary_Nitrogen_Index"].notna()) & (pka_numeric > 9.5), "3° amine w pKa > 9.5"] = -2
    
    return df

def step9_neighbors_with_steric_hindrance(df):
    # Step 9: Neighbors with steric hinderance / clash to N (Score -1)
    def is_bulky_substituent(atom):
        """Check if this atom or its substituents form a bulky group"""
        symbol = atom.GetSymbol()

        # CF3 group
        if symbol == "C":
            fluorine_count = sum(1 for nbr in atom.GetNeighbors() if nbr.GetSymbol() == "F")
            if fluorine_count >= 3:
                return True

        # Sulfonyl / Sulfonamide
        if symbol == "S":
            oxygens = sum(1 for nbr in atom.GetNeighbors() if nbr.GetSymbol() == "O")
            if oxygens >= 2:
                return True

        return False

    def has_aromatic_substituent(atom, exclude_idx):
        """Check if this atom is attached to an aromatic ring (phenyl-like)"""
        for nbr in atom.GetNeighbors():
            if nbr.GetIdx() != exclude_idx and nbr.GetIsAromatic():
                return True
        return False

    def check_steric_hindrance(mol, n_index):
        if n_index == -1 or n_index is None:
            return 0

        try:
            n_atom = mol.GetAtomWithIdx(int(n_index))
        except:
            return 0

        # ✅ Rule 1: If nitrogen itself is in a ring → return 0
        if n_atom.IsInRing():
            return 0

        # Level-1 neighbors of N
        level1_neighbors = [a for a in n_atom.GetNeighbors()]

        for level1 in level1_neighbors:
            # Level-2 neighbors (excluding N)
            level2_neighbors = [a for a in level1.GetNeighbors() if a.GetIdx() != n_atom.GetIdx()]

            for level2 in level2_neighbors:
                # ✅ Rule 2: Skip if level-2 atom is in a ring
                if level2.IsInRing():
                    continue

                # ✅ Check for aromatic substituent on level-2 (phenyl)
                if has_aromatic_substituent(level2, exclude_idx=level1.GetIdx()):
                    return -1

                # ✅ Check if level-2 atom itself is bulky
                if is_bulky_substituent(level2):
                    return -1

                # ✅ Check for alkyl chain: If level-2 is carbon and has any extra carbon neighbor
                if level2.GetSymbol() == "C":
                    extra_carbons = [nbr for nbr in level2.GetNeighbors() if nbr.GetSymbol() == "C" and nbr.GetIdx() != level1.GetIdx()]
                    if len(extra_carbons) >= 1:  # even 1 extra carbon means bulky
                        return -1

                # ✅ Check branching (tert-butyl-like)
                if level2.GetSymbol() == "C":
                    carbon_neighbors = sum(1 for nbr in level2.GetNeighbors() if nbr.GetSymbol() == "C" and nbr.GetIdx() != level1.GetIdx())
                    if carbon_neighbors >= 2:
                        return -1

                # ✅ Check for small alkyl groups (methyl/ethyl/propyl)
                if level2.GetSymbol() == "C":
                    hydrogens = level2.GetTotalNumHs()
                    if hydrogens in [2, 3]:  # CH2 or CH3
                        return -1

        return 0

    # Apply logic to DataFrame
    results = []
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(row['SMILES'])
        steric_flag = 0

        # Check secondary nitrogen
        if pd.notna(row['Secondary_Nitrogen_Index']) and row['Secondary_Nitrogen_Index'] != -1:
            steric_flag = check_steric_hindrance(mol, row['Secondary_Nitrogen_Index'])

        # If still 0, check tertiary nitrogen
        if steric_flag == 0 and pd.notna(row['Tertiary_Nitrogen_Index']) and row['Tertiary_Nitrogen_Index'] != -1:
            steric_flag = check_steric_hindrance(mol, row['Tertiary_Nitrogen_Index'])

        results.append(steric_flag)

    # Add column
    df['Steric hindrance next to N'] = results
    return df

def step10_nitrogen_part_of_guanidine(df):
    # Step 10: Nitrogen is part of Guanidine functionality (Score -1)
    # Define guanidine SMARTS pattern: N=C(N)N
    guanidine_smarts = "NC(=N)N"
    guanidine_pattern = Chem.MolFromSmarts(guanidine_smarts)

    # Create a new column for the result
    df["N is part of guanidine"] = 0

    for i, row in df.iterrows():
        smiles = row["SMILES"]
        n_index_str = row["Nitrogen_Index"]

        # Validate index
        if pd.isna(n_index_str) or not str(n_index_str).strip():
            continue

        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                continue

            # Convert Nitrogen_Index to integer (if it's string)
            n_index = int(float(n_index_str))

            # Check if atom index exists
            if n_index >= mol.GetNumAtoms():
                continue

            # Find all matches for guanidine in the molecule
            matches = mol.GetSubstructMatches(guanidine_pattern)

            # Check if the given nitrogen index is part of any match
            for match in matches:
                if n_index in match:
                    df.at[i, "N is part of guanidine"] = -1
                    break
        except Exception as e:
            print(f"Error processing row {i}: {e}")
    
    return df

def step11_amide_nitrogen_part_of_resonating_ring(df):
    # Step 11: amide nitrogen is part of resonating (aromatic) ring (Score -1)
    def is_amide_n_in_resonating_ring(smiles, n_index_str):
        if pd.isna(smiles) or pd.isna(n_index_str) or not str(n_index_str).strip():
            return 0
        try:
            n_index = int(float(n_index_str))
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return 0
            
            n_atom = mol.GetAtomWithIdx(n_index)
            if n_atom.GetSymbol() != 'N':
                return 0

            # Check if nitrogen is in a ring
            if not n_atom.IsInRing():
                return 0

            # Check if it's an amide nitrogen:
            # Amide nitrogen is attached to a carbon that has a double bond with oxygen
            for nbr in n_atom.GetNeighbors():
                if nbr.GetSymbol() == 'C':
                    for bond in nbr.GetBonds():
                        if bond.GetBeginAtom().GetIdx() == nbr.GetIdx() or bond.GetEndAtom().GetIdx() == nbr.GetIdx():
                            other_atom = bond.GetOtherAtom(nbr)
                            if other_atom.GetSymbol() == 'O' and bond.GetBondType().name == 'DOUBLE':
                                return -1
            return 0
        except:
            return 0

    # Apply function
    df['N is part of resonating (aromatic) ring'] = df.apply(lambda row: is_amide_n_in_resonating_ring(row['SMILES'], row['Nitrogen_Index']), axis=1)
    return df

def step12_nitrogen_part_of_amides_ureas_etc(df):
    # Step 12: Nitrogen is part of Amides, Ureas, Carbamates, and Related Compounds (Score -3)
    # Define SMARTS patterns for amide-like functionalities
    patterns = [
        Chem.MolFromSmarts("C(=O)N"),       # Amides (open-chain and cyclic, SMARTS works for both)
        Chem.MolFromSmarts("NC(=O)N"),      # Ureas
        Chem.MolFromSmarts("OC(=O)N"),      # Carbamates
        Chem.MolFromSmarts("SC(=O)N"),      # Thiocarbamates
        Chem.MolFromSmarts("NC(=S)N"),      # Thioureas
        Chem.MolFromSmarts("C1(=O)NCC1"),   # Simple lactam (cyclic amide) – but better to rely on generic C(=O)N match
    ]
    # Function to check if nitrogen belongs to these functionalities
    def check_amide_type(smiles, nitrogen_index_str):
        if pd.isna(smiles) or pd.isna(nitrogen_index_str) or not str(nitrogen_index_str).strip():
            return 0
        try:
            nitrogen_index = int(float(nitrogen_index_str))
            mol = Chem.MolFromSmiles(smiles)
            if mol is None or not (0 <= nitrogen_index < mol.GetNumAtoms()):
                return 0
            atom = mol.GetAtomWithIdx(nitrogen_index)
            if atom.GetSymbol() != 'N':
                return 0
            for patt in patterns:
                matches = mol.GetSubstructMatches(patt)
                for match in matches:
                    if nitrogen_index in match:
                        return -3
            return 0
        except (ValueError, TypeError, RuntimeError):
            return 0

    # Apply function row-wise
    df['N is part of amide, urea, carbamates and related functionality'] = df.apply(
        lambda row: check_amide_type(row.get('SMILES'), row.get('Nitrogen_Index')),
        axis=1
    )
    return df

def step13_n_part_of_sulfonamides(df):
    # Step 13: N is part of Sulfonamides (Score -4)
    # Strict sulfonamide SMARTS
    SULF_SMARTS = "[SX4](=O)(=O)[NX3]"
    sulf_pattern = Chem.MolFromSmarts(SULF_SMARTS)

    def parse_indices(indices_str):
        """Convert string of indices like '1, 2, 3' into list of integers."""
        if pd.isna(indices_str) or not str(indices_str).strip():
            return []
        return [int(x.strip()) for x in re.split(r'[,\s]+', str(indices_str)) if x.strip().isdigit()]

    def score_sulfonamide(smiles, raw_indices):
        if pd.isna(smiles) or not smiles.strip():
            return 0
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return 0

        # Quick check: if no sulfur, return 0
        if not any(atom.GetSymbol() == 'S' for atom in mol.GetAtoms()):
            return 0

        # Normalize nitrogen indices
        norm_indices = []
        n_atoms = mol.GetNumAtoms()
        for idx in parse_indices(raw_indices):
            if 0 <= idx < n_atoms:
                norm_indices.append(idx)
            elif 1 <= idx <= n_atoms:  # If 1-based index
                norm_indices.append(idx - 1)

        # Check matches
        matches = mol.GetSubstructMatches(sulf_pattern)

        if not matches:
            return 0

        # Collect nitrogen indices from matches
        sulfonamide_N = set()
        for match in matches:
            for atom_idx in match:
                if mol.GetAtomWithIdx(atom_idx).GetSymbol() == 'N':
                    sulfonamide_N.add(atom_idx)

        result = -4 if any(idx in sulfonamide_N for idx in norm_indices) else 0
        return result

    df['N is part of Sulfonamides'] = df.apply(
        lambda r: score_sulfonamide(r['SMILES'], r['Nitrogen_Index']),
        axis=1
    )
    return df

def step14_activating_tertiary_amines_with_ch2_aryl(df):
    # Step 14: Activating: Tertiary amines with −CH2−aryl moiety (Score +2)
    def check_ch2_aryl(smiles, tertiary_n_idx_str):
        tertiary_n_idx = -1
        if pd.notna(tertiary_n_idx_str) and str(tertiary_n_idx_str).strip():
            try:
                tertiary_n_idx = int(float(tertiary_n_idx_str))
            except (ValueError, TypeError):
                tertiary_n_idx = -1

        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return 0
            
            # Ensure the index is valid
            atoms = mol.GetAtoms()
            if tertiary_n_idx < 0 or tertiary_n_idx >= len(atoms):
                return 0
            
            nitrogen = atoms[tertiary_n_idx]
            if nitrogen.GetAtomicNum() != 7:  # Check if it's nitrogen
                return 0
            
            # For each neighbor of the nitrogen
            for nbr in nitrogen.GetNeighbors():
                if nbr.GetAtomicNum() == 6:  # Carbon neighbor
                    # Check if it's CH2 (two hydrogens and bonded to N and another carbon)
                    if nbr.GetDegree() == 3:  # N + 2 other bonds
                        h_count = sum(1 for x in nbr.GetNeighbors() if x.GetAtomicNum() == 1)
                        if h_count == 2:  # CH2 group
                            # Now check if the other neighbor (not N) is aromatic carbon
                            for next_nbr in nbr.GetNeighbors():
                                if next_nbr.GetIdx() != tertiary_n_idx and next_nbr.GetAtomicNum() == 6:
                                    if next_nbr.GetIsAromatic():
                                        return 2  # Found CH2 connected to aromatic ring
            return 0
        except:
            return 0

    # Apply function to each row
    df["Tertiary amines with −CH2−aryl moiety"] = df.apply(
        lambda row: check_ch2_aryl(row.get("SMILES"), row.get("Tertiary_Nitrogen_Index")), axis=1
    )

    # Replace 2 with +2 as string (as in original)
    df["Tertiary amines with −CH2−aryl moiety"] = df["Tertiary amines with −CH2−aryl moiety"].replace({2: "+2"})
    return df

def step15_activating_tertiary_amines_with_aromatic_dialkyl(df):
    # Step 15: Activating: Tertiary amines with aromatic dialkyl (+1)
    # Create a new column with default value 0
    df["Tertiary amines with aromatic dialkyl moiety"] = 0

    # Iterate through rows
    for index, row in df.iterrows():
        smiles = row["SMILES"]
        t_nitrogen_index = row["Tertiary_Nitrogen_Index"]
        
        if pd.isna(smiles) or pd.isna(t_nitrogen_index):
            continue
        
        try:
            t_nitrogen_index = int(t_nitrogen_index)
        except ValueError:
            continue
        
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or t_nitrogen_index >= mol.GetNumAtoms():
            continue
        
        atom = mol.GetAtomWithIdx(t_nitrogen_index)
        
        if atom.GetSymbol() != "N" or atom.GetDegree() != 3:
            continue
        
        neighbors = atom.GetNeighbors()
        
        aromatic_count = 0
        alkyl_count = 0
        
        for nbr in neighbors:
            if nbr.GetSymbol() == "C":
                if nbr.GetIsAromatic():
                    aromatic_count += 1
                else:
                    alkyl_count += 1
        
        # Check for aromatic dialkyl condition: 1 aromatic carbon + 2 alkyl carbons
        if aromatic_count == 1 and alkyl_count == 2:
            df.at[index, "Tertiary amines with aromatic dialkyl moiety"] = "+1"
    
    return df

def step16_activating_tertiary_amines_with_nitro_group(df):
    # Step 16: Activating: Tertiary amines with nitro group (Score +2)
    # Initialize the new column with 0
    df['Tertiary amines with nitro group'] = 0

    # Define nitro group SMARTS
    nitro_smarts = Chem.MolFromSmarts('[NX3](=O)=O')

    for idx, row in df.iterrows():
        smiles = row['SMILES']
        tertiary_n_indices = str(row['Tertiary_Nitrogen_Index']).split(';')  # In case multiple indices are separated by ;
        
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue  # Skip invalid SMILES
        
        for n_idx in tertiary_n_indices:
            if n_idx.strip() == '' or n_idx.strip() == '-4':
                continue  # Skip empty or invalid entries
            
            try:
                n_idx = int(n_idx)
            except ValueError:
                continue
            
            atom = mol.GetAtomWithIdx(n_idx)
            if atom.GetSymbol() == 'N':  # Confirm it's a nitrogen
                # Check neighbors for nitro group attachment
                for nbr in atom.GetNeighbors():
                    if nbr.GetSymbol() == 'N':
                        continue
                # Check if nitro group exists in the molecule
                nitro_matches = mol.GetSubstructMatches(nitro_smarts)
                # Check if this nitrogen is directly bonded to a nitro nitrogen
                connected_to_nitro = False
                for match in nitro_matches:
                    if n_idx in match:
                        connected_to_nitro = True
                        break
                
                if connected_to_nitro:
                    df.at[idx, 'Tertiary amines with nitro group'] = '+2'
                    break
    
    return df

def step17_secondary_amines_attached_with_ewg(df):
    # Step 17: Secondary amines attached with electron withdrawing groups (Score -5)
    # Define SMARTS patterns
    pattern_CO_NH_CO = Chem.MolFromSmarts('[CX3](=O)N[CX3](=O)')   # CO-NH-CO
    pattern_SO2_NH_SO2 = Chem.MolFromSmarts('[SX4](=O)(=O)N[SX4](=O)(=O)')  # SO2-NH-SO2
    pattern_CO_NH_SO2 = Chem.MolFromSmarts('[CX3](=O)N[SX4](=O)(=O)')       # CO-NH-SO2

    results = []

    for i, row in df.iterrows():
        smiles = row['SMILES']
        sec_indices = str(row['Secondary_Nitrogen_Index']).split(',')
        mol = Chem.MolFromSmiles(smiles)
        
        if mol is None:
            results.append(0)
            continue
        
        flag = 0
        for idx in sec_indices:
            idx = idx.strip()
            if not idx.replace('.', '', 1).isdigit():
                continue
            idx = int(float(idx))  # Handle floats like 4.0
            if idx >= mol.GetNumAtoms():
                continue
            
            # Get matches for all patterns
            matches_CO = mol.GetSubstructMatches(pattern_CO_NH_CO)
            matches_SO2 = mol.GetSubstructMatches(pattern_SO2_NH_SO2)
            matches_CO_SO2 = mol.GetSubstructMatches(pattern_CO_NH_SO2)
            
            # Check if index is part of any match
            for match in matches_CO + matches_SO2 + matches_CO_SO2:
                if idx in match:
                    flag = -5
                    break
            if flag == -5:
                break
        
        results.append(flag)

    df['Secondary amines with EWG'] = results
    return df

def step18_final_score_and_likelihood(df):
    # Step 18: Final: calculating score and reporting likelihood
    # Identify columns from 'Tertiary_Nitrogen_Present' to 'Secondary amines with EWG'
    start_col = 'Tertiary_Nitrogen_Present'
    end_col = 'Secondary amines with EWG'
    cols_to_sum = df.loc[:, start_col:end_col].columns

    # Convert values like '+2' to numeric
    df[cols_to_sum] = df[cols_to_sum].map(lambda x: float(str(x).replace('+', '')) if pd.notna(x) else 0)

    # Compute Score
    df['Score'] = df[cols_to_sum].sum(axis=1)

    # Classify Likelihood
    def classify_likelihood(score):
        if score >= -1:
            return 'Very likely'
        elif score in [-2, -3]:
            return 'Likely'
        elif score in [-4, -5]:
            return 'Less likely'
        else:
            return 'Unlikely'

    df['Likelihood'] = df['Score'].apply(classify_likelihood)

    # Reorder columns: insert Score and Likelihood after pKa_25 and before Nitrogen_Index
    cols = list(df.columns)

    # Remove existing Score and Likelihood from the list (to avoid duplicates)
    cols = [c for c in cols if c not in ['Score', 'Likelihood']]

    insert_pos = cols.index('Nitrogen_Index')  # position before Nitrogen_Index
    cols.insert(insert_pos, 'Likelihood')
    cols.insert(insert_pos, 'Score')

    # Reorder DataFrame
    df = df[cols]
    return df


def step19_visualize_nitrogen_centers(df):
    """
    Generate base64 encoded images with atom indices for visualization.
    This adds a 'molecule_image_base64' column to the DataFrame.
    """
    try:
        from rdkit.Chem.Draw import rdMolDraw2D
        
        # Settings
        img_size = (350, 350)
        images = []
        
        print("Generating molecular visualizations with atom indices...")
        
        for idx, row in df.iterrows():
            try:
                smiles = row.get("SMILES", "")
                if pd.isna(smiles) or not str(smiles).strip():
                    images.append(None)
                    continue
                
                mol = Chem.MolFromSmiles(str(smiles))
                if mol is None:
                    images.append(None)
                    continue
                
                # Compute 2D coordinates
                Chem.rdDepictor.Compute2DCoords(mol)
                
                # Create drawer
                drawer = rdMolDraw2D.MolDraw2DCairo(img_size[0], img_size[1])
                opts = drawer.drawOptions()
                opts.addAtomIndices = True  # Show atom indices
                
                # Highlight nitrogen atoms if available
                highlight_atoms = []
                nitrogen_indices = row.get("Nitrogen_Index", "")
                if pd.notna(nitrogen_indices) and str(nitrogen_indices).strip():
                    try:
                        indices = [int(float(x.strip())) for x in str(nitrogen_indices).split(',') if x.strip()]
                        highlight_atoms = [i for i in indices if 0 <= i < mol.GetNumAtoms()]
                    except:
                        pass  # Continue without highlighting if parsing fails
                
                # Draw molecule
                if highlight_atoms:
                    drawer.DrawMolecule(mol, highlightAtoms=highlight_atoms)
                else:
                    drawer.DrawMolecule(mol)
                
                drawer.FinishDrawing()
                
                # Convert to base64
                img_b64 = base64.b64encode(drawer.GetDrawingText()).decode('utf-8')
                images.append(img_b64)
                
            except Exception as e:
                print(f"Error generating image for row {idx}: {e}")
                images.append(None)
        
        # Add the base64 images as a new column
        df['molecule_image_base64'] = images
        
        successful_images = sum(1 for img in images if img is not None)
        print(f"Generated {successful_images}/{len(df)} molecular visualizations")
        
    except ImportError as e:
        print(f"Warning: Could not import rdMolDraw2D for visualization: {e}")
        df['molecule_image_base64'] = [None] * len(df)
    except Exception as e:
        print(f"Error in visualization step: {e}")
        df['molecule_image_base64'] = [None] * len(df)
    
    return df

def process_step1(input_path, output_path):
    # Step 1: Identify nitrogens, add indices, empty pKa, and 2D visualization
    df = pd.read_csv(input_path, dtype=str)
    
    df = step1_identify_nitrogens(df)
    
    # Add empty pKa column
    df['pKa_25'] = ''  # Empty for user to fill
    
    # Add 2D structure (base64)
    df = step19_visualize_nitrogen_centers(df)
    
    # Reorder columns as per outline
    columns = ['Name', 'SMILES', 'Ground-truth', 'Nitrogen_Index', 'Secondary_Nitrogen_Index', 
               'Tertiary_Nitrogen_Index', 'molecule_image_base64', 'pKa_25']
    # Keep only relevant columns, add others if present
    df = df[[col for col in columns if col in df.columns]]
    
    df.to_csv(output_path, index=False)
    print(f"✅ Step 1 complete. Output file for user to fill pKa: {output_path}")

def process_step3(input_path, output_path):
    # Step 3: Compute scores using filled pKa
    df = pd.read_csv(input_path, dtype=str)
    
    # Assume user has filled pKa_25; proceed with rules
    df = step3_identify_tertiary_nitrogens(df)
    df = step4_identify_tertiary_nh_with_bulky_groups(df)
    df = step5_aromatic_dialkyl_3_amine_w_ewg(df)
    df = step6_nitrosation_centers_other_than_n(df)
    df = step7_2_amine_with_pka_gt_9_5(df)
    df = step8_3_amine_with_pka_gt_9_5(df)
    df = step9_neighbors_with_steric_hindrance(df)
    df = step10_nitrogen_part_of_guanidine(df)
    df = step11_amide_nitrogen_part_of_resonating_ring(df)
    df = step12_nitrogen_part_of_amides_ureas_etc(df)
    df = step13_n_part_of_sulfonamides(df)
    df = step14_activating_tertiary_amines_with_ch2_aryl(df)
    df = step15_activating_tertiary_amines_with_aromatic_dialkyl(df)
    df = step16_activating_tertiary_amines_with_nitro_group(df)
    df = step17_secondary_amines_attached_with_ewg(df)
    df = step18_final_score_and_likelihood(df)
    
    # Optionally re-run visualization if needed (e.g., if user changed something)
    # df = step19_visualize_nitrogen_centers(df)
    
    df.to_csv(output_path, index=False)
    print(f"✅ Step 3 complete. Final scored file: {output_path}")

def process_rule_based(input_path, output_path):
    # Read input as strings to avoid float issues
    df = pd.read_csv(input_path, dtype=str)
    
    # Chain all steps in memory
    df = step1_identify_nitrogens(df)
    df = step3_identify_tertiary_nitrogens(df)
    df = step4_identify_tertiary_nh_with_bulky_groups(df)
    df = step5_aromatic_dialkyl_3_amine_w_ewg(df)
    df = step6_nitrosation_centers_other_than_n(df)
    df = step7_2_amine_with_pka_gt_9_5(df)
    df = step8_3_amine_with_pka_gt_9_5(df)
    df = step9_neighbors_with_steric_hindrance(df)
    df = step10_nitrogen_part_of_guanidine(df)
    df = step11_amide_nitrogen_part_of_resonating_ring(df)
    df = step12_nitrogen_part_of_amides_ureas_etc(df)
    df = step13_n_part_of_sulfonamides(df)
    df = step14_activating_tertiary_amines_with_ch2_aryl(df)
    df = step15_activating_tertiary_amines_with_aromatic_dialkyl(df)
    df = step16_activating_tertiary_amines_with_nitro_group(df)
    df = step17_secondary_amines_attached_with_ewg(df)
    df = step18_final_score_and_likelihood(df)
    df = step19_visualize_nitrogen_centers(df)
    
    # Save final CSV
    df.to_csv(output_path, index=False)
    print(f"✅ Processing complete. Final file saved as {output_path}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Rule-based processing for nitrosation analysis.")
    parser.add_argument("--input", default="surfactants_for_deck.csv", help="Input CSV file path")
    parser.add_argument("--output", default="01_final_score.csv", help="Output CSV file path")
    args = parser.parse_args()
    
    process_rule_based(args.input, args.output)