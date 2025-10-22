import argparse
import os
import sys
import logging
from pathlib import Path
from GAT.inference import predict_and_visualize

# Add current directory to sys.path
sys.path.append(os.path.abspath(os.path.dirname(__file__)))

from rule_based.rule_based import process_rule_based

# Set up logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("rule_based_pipeline.log"),
        logging.StreamHandler(sys.stdout)
    ]
)
logger = logging.getLogger(__name__)

def setup_output_dir(output_dir):
    """Create output directory if it doesn't exist."""
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    return output_path

def validate_input_file(input_file, model_type):
    """Validate if input CSV file exists and has required columns based on model type."""
    if not os.path.exists(input_file):
        logger.error(f"Input file {input_file} does not exist.")
        sys.exit(1)
    try:
        import pandas as pd
        df = pd.read_csv(input_file)
        
        if model_type == "rule":
            required_columns = ["Name", "SMILES", "pKa_25"]
        elif model_type == "gat":
            required_columns = ["Name", "SMILES"]
        else:
            logger.error(f"Unknown model type: {model_type}")
            sys.exit(1)

        missing = [col for col in required_columns if col not in df.columns]
        if missing:
            logger.error(f"Input CSV missing required columns: {missing}")
            sys.exit(1)
    except Exception as e:
        logger.error(f"Error reading input CSV {input_file}: {e}")
        sys.exit(1)
    return True

def visualize_nitrogen_centers(csv_path, output_dir):
    """Generate molecular structure images with highlighted nitrogen atoms."""
    try:
        import pandas as pd
        from rdkit import Chem
        from rdkit.Chem import Draw
        from rdkit.Chem.Draw import rdMolDraw2D
        import os
        
        logger.info(f"Reading processed data from {csv_path}")
        df = pd.read_csv(csv_path)
        
        # Create subdirectory for nitrogen visualizations
        nitrogen_viz_dir = os.path.join(output_dir, "nitrogen_centers")
        os.makedirs(nitrogen_viz_dir, exist_ok=True)
        
        successful_viz = 0
        for idx, row in df.iterrows():
            try:
                name = row.get("Name", f"compound_{idx}")
                smi = row.get("SMILES")
                nitrogen_indices = row.get("Nitrogen_Index", "")
                
                if pd.isna(smi) or not str(smi).strip():
                    logger.warning(f"Skipping {name}: Invalid SMILES")
                    continue
                    
                mol = Chem.MolFromSmiles(str(smi))
                if mol is None:
                    logger.warning(f"Skipping {name}: Could not parse SMILES")
                    continue
                
                # Parse nitrogen indices
                highlight_atoms = []
                if pd.notna(nitrogen_indices) and str(nitrogen_indices).strip():
                    try:
                        indices = [int(float(x.strip())) for x in str(nitrogen_indices).split(',') if x.strip()]
                        highlight_atoms = [i for i in indices if 0 <= i < mol.GetNumAtoms()]
                    except:
                        logger.warning(f"Could not parse nitrogen indices for {name}")
                
                # Generate image with highlighted atoms
                if highlight_atoms:
                    img = Draw.MolToImage(mol, highlightAtoms=highlight_atoms, size=(400, 400))
                else:
                    img = Draw.MolToImage(mol, size=(400, 400))
                
                # Clean filename
                safe_name = "".join(c for c in str(name) if c.isalnum() or c in (' ', '-', '_')).rstrip()
                filename = f"nitrogen_{safe_name}_{idx}.png"
                filepath = os.path.join(nitrogen_viz_dir, filename)
                
                img.save(filepath)
                successful_viz += 1
                
            except Exception as e:
                logger.warning(f"Error visualizing compound {idx} ({name}): {e}")
                continue
        
        logger.info(f"Generated {successful_viz} nitrogen center visualizations in {nitrogen_viz_dir}")
        
    except Exception as e:
        logger.error(f"Error in nitrogen center visualization: {e}")
        raise

def visualize_nitrosamine_products(csv_path, output_dir):
    """Generate visualizations of potential nitrosamine products."""
    try:
        import pandas as pd
        from rdkit import Chem
        from rdkit.Chem import Draw
        import os
        
        logger.info("Generating nitrosamine product visualizations...")
        df = pd.read_csv(csv_path)
        
        # Create subdirectory
        nitrosamine_viz_dir = os.path.join(output_dir, "nitrosamine_products")
        os.makedirs(nitrosamine_viz_dir, exist_ok=True)
        
        successful_viz = 0
        for idx, row in df.iterrows():
            try:
                name = row.get("Name", f"compound_{idx}")
                smi = row.get("SMILES")
                likelihood = row.get("Likelihood", "Unknown")
                
                if pd.isna(smi) or not str(smi).strip():
                    continue
                    
                mol = Chem.MolFromSmiles(str(smi))
                if mol is None:
                    continue
                
                # Create image with likelihood information
                img = Draw.MolToImage(mol, size=(400, 400))
                
                # Clean filename and include likelihood
                safe_name = "".join(c for c in str(name) if c.isalnum() or c in (' ', '-', '_')).rstrip()
                filename = f"nitrosamine_{safe_name}_{likelihood}_{idx}.png"
                filepath = os.path.join(nitrosamine_viz_dir, filename)
                
                img.save(filepath)
                successful_viz += 1
                
            except Exception as e:
                logger.warning(f"Error visualizing nitrosamine for compound {idx}: {e}")
                continue
        
        logger.info(f"Generated {successful_viz} nitrosamine product visualizations in {nitrosamine_viz_dir}")
        
    except Exception as e:
        logger.error(f"Error in nitrosamine product visualization: {e}")
        raise

def visualize_denitrosated_atoms(csv_path, output_dir):
    """Generate visualizations highlighting atoms involved in denitrosation."""
    try:
        import pandas as pd
        from rdkit import Chem
        from rdkit.Chem import Draw
        import os
        
        logger.info("Generating denitrosated atom visualizations...")
        df = pd.read_csv(csv_path)
        
        # Create subdirectory
        denitros_viz_dir = os.path.join(output_dir, "denitrosated_atoms")
        os.makedirs(denitros_viz_dir, exist_ok=True)
        
        successful_viz = 0
        for idx, row in df.iterrows():
            try:
                name = row.get("Name", f"compound_{idx}")
                smi = row.get("SMILES")
                
                if pd.isna(smi) or not str(smi).strip():
                    continue
                    
                mol = Chem.MolFromSmiles(str(smi))
                if mol is None:
                    continue
                
                # Highlight reactive centers based on various nitrogen indices
                highlight_atoms = []
                
                # Collect all nitrogen-related indices
                for col in ["Secondary_Nitrogen_Index", "Tertiary_Nitrogen_Index"]:
                    indices_str = row.get(col, "")
                    if pd.notna(indices_str) and str(indices_str).strip():
                        try:
                            indices = [int(float(x.strip())) for x in str(indices_str).split(',') if x.strip()]
                            highlight_atoms.extend([i for i in indices if 0 <= i < mol.GetNumAtoms()])
                        except:
                            continue
                
                # Generate image
                if highlight_atoms:
                    # Remove duplicates
                    highlight_atoms = list(set(highlight_atoms))
                    img = Draw.MolToImage(mol, highlightAtoms=highlight_atoms, size=(400, 400))
                else:
                    img = Draw.MolToImage(mol, size=(400, 400))
                
                # Clean filename
                safe_name = "".join(c for c in str(name) if c.isalnum() or c in (' ', '-', '_')).rstrip()
                filename = f"denitrosated_{safe_name}_{idx}.png"
                filepath = os.path.join(denitros_viz_dir, filename)
                
                img.save(filepath)
                successful_viz += 1
                
            except Exception as e:
                logger.warning(f"Error visualizing denitrosated atoms for compound {idx}: {e}")
                continue
        
        logger.info(f"Generated {successful_viz} denitrosated atom visualizations in {denitros_viz_dir}")
        
    except Exception as e:
        logger.error(f"Error in denitrosated atom visualization: {e}")
        raise

def run_pipeline(input_file, output_dir, visualize):
    """Run the rule-based pipeline."""
    output_path = setup_output_dir(output_dir)
    logger.info(f"Starting pipeline with input: {input_file}, output_dir: {output_dir}")

    # Define default output file name
    final_csv = output_path / "rule_based_predictions.csv"

    # Apply Rule-Based Logic (all steps are now handled internally)
    logger.info("-" * 50)
    logger.info("Running Rule-Based Logic")
    try:
        process_rule_based(input_file, str(final_csv))
        logger.info(f"Final output CSV saved to {final_csv}")
    except Exception as e:
        logger.error(f"Error in rule_based_logic: {e}")
        sys.exit(1)

    # Run visualization if requested
    if visualize:
        logger.info("-" * 50)
        logger.info("Generating visualizations...")
        try:
            # Create visualization output directory
            viz_output_dir = output_path / "visualizations"
            viz_output_dir.mkdir(exist_ok=True)
            
            logger.info("Visualizing nitrogen centers...")
            visualize_nitrogen_centers(str(final_csv), str(viz_output_dir))
            
            logger.info("Visualizing nitrosamine products...")
            visualize_nitrosamine_products(str(final_csv), str(viz_output_dir))

            logger.info("Visualizing denitrosated atoms...")
            visualize_denitrosated_atoms(str(final_csv), str(viz_output_dir))
            
            logger.info(f"Visualizations saved in {viz_output_dir}")
        except Exception as e:
            logger.error(f"Error during visualization: {e}")
            # Don't exit, the main CSV is still generated

    logger.info("Pipeline completed successfully!")

def run_gat_predict(input_file, model_path, output_dir):
    """Run GAT prediction on input CSV."""
    output_path = setup_output_dir(output_dir)
    csv_path = output_path / "gat_predictions.csv"
    logger.info(f"Running GAT prediction with input: {input_file}, model: {model_path}, output: {csv_path}")
    try:
        predict_and_visualize(input_file, model_path, output_csv=str(csv_path))
        logger.info(f"GAT prediction saved to {csv_path} successfully")
    except Exception as e:
        logger.error(f"Error in GAT prediction: {e}")
        sys.exit(1)

def main():
    parser = argparse.ArgumentParser(description="CLI for Rule-Based and GAT Chemical Pipeline")
    subparsers = parser.add_subparsers(dest="command", required=True)

    # Rule-based pipeline parser
    rule_parser = subparsers.add_parser("rule", help="Run rule-based pipeline")
    rule_parser.add_argument(
        "-i", "--input",
        required=True,
        help="Path to input CSV file (e.g., multiple_n.csv)"
    )
    rule_parser.add_argument(
        "-o", "--output-dir",
        default="data",
        help="Directory to save output files (default: data/)"
    )
    rule_parser.add_argument(
        "--visualize",
        action="store_true",
        help="Generate visualizations for the rule-based pipeline results"
    )

    # GAT prediction parser
    gat_parser = subparsers.add_parser("gat", help="Run GAT prediction")
    gat_parser.add_argument(
        "-i", "--input",
        required=True,
        help="Path to input CSV file"
    )
    gat_parser.add_argument(
        "-m", "--model",
        required=True,
        help="Path to trained model file"
    )
    gat_parser.add_argument(
        "-o", "--output-dir",
        default="data",
        help="Directory to save output files (default: data/)"
    )
    
    args = parser.parse_args()

    if args.command == "rule":
        validate_input_file(args.input, args.command)
        run_pipeline(args.input, args.output_dir, args.visualize)
    elif args.command == "gat":
        validate_input_file(args.input, args.command)
        run_gat_predict(args.input, args.model, args.output_dir)
    else:
        parser.print_help()

if __name__ == "__main__":
    main()


# import argparse
# import os
# import sys
# import logging
# from pathlib import Path

# # Add current directory to sys.path
# sys.path.append(os.path.abspath(os.path.dirname(__file__)))

# from rule_based.rule_based import process_rule_based, process_step1, process_step3
# from GAT.inference import predict_and_visualize

# # Set up logging
# logging.basicConfig(
#     level=logging.INFO,
#     format="%(asctime)s - %(levelname)s - %(message)s",
#     handlers=[
#         logging.FileHandler("rule_based_pipeline.log"),
#         logging.StreamHandler(sys.stdout)
#     ]
# )
# logger = logging.getLogger(__name__)

# def setup_output_dir(output_dir):
#     """Create output directory if it doesn't exist."""
#     output_path = Path(output_dir)
#     output_path.mkdir(parents=True, exist_ok=True)
#     return output_path

# def validate_input_file(input_file, model_type):
#     """Validate if input CSV file exists and has required columns based on model type."""
#     if not os.path.exists(input_file):
#         logger.error(f"Input file {input_file} does not exist.")
#         sys.exit(1)
#     try:
#         import pandas as pd
#         df = pd.read_csv(input_file)
        
#         if model_type in ["rule", "rule-step1", "rule-step3"]:
#             required_columns = ["Name", "SMILES"]
#             # For rule-step3, pKa_25 is required
#             if model_type == "rule-step3":
#                 required_columns.append("pKa_25")
#         elif model_type == "gat":
#             required_columns = ["Name", "SMILES"]
#         else:
#             logger.error(f"Unknown model type: {model_type}")
#             sys.exit(1)

#         missing = [col for col in required_columns if col not in df.columns]
#         if missing:
#             logger.error(f"Input CSV missing required columns: {missing}")
#             sys.exit(1)
#     except Exception as e:
#         logger.error(f"Error reading input CSV {input_file}: {e}")
#         sys.exit(1)
#     return True

# def visualize_nitrogen_centers(csv_path, output_dir):
#     """Generate molecular structure images with highlighted nitrogen atoms."""
#     try:
#         import pandas as pd
#         from rdkit import Chem
#         from rdkit.Chem import Draw
#         from rdkit.Chem.Draw import rdMolDraw2D
#         import os
        
#         logger.info(f"Reading processed data from {csv_path}")
#         df = pd.read_csv(csv_path)
        
#         # Create subdirectory for nitrogen visualizations
#         nitrogen_viz_dir = os.path.join(output_dir, "nitrogen_centers")
#         os.makedirs(nitrogen_viz_dir, exist_ok=True)
        
#         successful_viz = 0
#         for idx, row in df.iterrows():
#             try:
#                 name = row.get("Name", f"compound_{idx}")
#                 smi = row.get("SMILES")
#                 nitrogen_indices = row.get("Nitrogen_Index", "")
                
#                 if pd.isna(smi) or not str(smi).strip():
#                     logger.warning(f"Skipping {name}: Invalid SMILES")
#                     continue
                    
#                 mol = Chem.MolFromSmiles(str(smi))
#                 if mol is None:
#                     logger.warning(f"Skipping {name}: Could not parse SMILES")
#                     continue
                
#                 # Parse nitrogen indices
#                 highlight_atoms = []
#                 if pd.notna(nitrogen_indices) and str(nitrogen_indices).strip():
#                     try:
#                         indices = [int(float(x.strip())) for x in str(nitrogen_indices).split(',') if x.strip()]
#                         highlight_atoms = [i for i in indices if 0 <= i < mol.GetNumAtoms()]
#                     except:
#                         logger.warning(f"Could not parse nitrogen indices for {name}")
                
#                 # Generate image with highlighted atoms
#                 if highlight_atoms:
#                     img = Draw.MolToImage(mol, highlightAtoms=highlight_atoms, size=(400, 400))
#                 else:
#                     img = Draw.MolToImage(mol, size=(400, 400))
                
#                 # Clean filename
#                 safe_name = "".join(c for c in str(name) if c.isalnum() or c in (' ', '-', '_')).rstrip()
#                 filename = f"nitrogen_{safe_name}_{idx}.png"
#                 filepath = os.path.join(nitrogen_viz_dir, filename)
                
#                 img.save(filepath)
#                 successful_viz += 1
                
#             except Exception as e:
#                 logger.warning(f"Error visualizing compound {idx} ({name}): {e}")
#                 continue
        
#         logger.info(f"Generated {successful_viz} nitrogen center visualizations in {nitrogen_viz_dir}")
        
#     except Exception as e:
#         logger.error(f"Error in nitrogen center visualization: {e}")
#         raise

# def visualize_nitrosamine_products(csv_path, output_dir):
#     """Generate visualizations of potential nitrosamine products."""
#     try:
#         import pandas as pd
#         from rdkit import Chem
#         from rdkit.Chem import Draw
#         import os
        
#         logger.info("Generating nitrosamine product visualizations...")
#         df = pd.read_csv(csv_path)
        
#         # Create subdirectory
#         nitrosamine_viz_dir = os.path.join(output_dir, "nitrosamine_products")
#         os.makedirs(nitrosamine_viz_dir, exist_ok=True)
        
#         successful_viz = 0
#         for idx, row in df.iterrows():
#             try:
#                 name = row.get("Name", f"compound_{idx}")
#                 smi = row.get("SMILES")
#                 likelihood = row.get("Likelihood", "Unknown")
                
#                 if pd.isna(smi) or not str(smi).strip():
#                     continue
                    
#                 mol = Chem.MolFromSmiles(str(smi))
#                 if mol is None:
#                     continue
                
#                 # Create image with likelihood information
#                 img = Draw.MolToImage(mol, size=(400, 400))
                
#                 # Clean filename and include likelihood
#                 safe_name = "".join(c for c in str(name) if c.isalnum() or c in (' ', '-', '_')).rstrip()
#                 filename = f"nitrosamine_{safe_name}_{likelihood}_{idx}.png"
#                 filepath = os.path.join(nitrosamine_viz_dir, filename)
                
#                 img.save(filepath)
#                 successful_viz += 1
                
#             except Exception as e:
#                 logger.warning(f"Error visualizing nitrosamine for compound {idx}: {e}")
#                 continue
        
#         logger.info(f"Generated {successful_viz} nitrosamine product visualizations in {nitrosamine_viz_dir}")
        
#     except Exception as e:
#         logger.error(f"Error in nitrosamine product visualization: {e}")
#         raise

# def visualize_denitrosated_atoms(csv_path, output_dir):
#     """Generate visualizations highlighting atoms involved in denitrosation."""
#     try:
#         import pandas as pd
#         from rdkit import Chem
#         from rdkit.Chem import Draw
#         import os
        
#         logger.info("Generating denitrosated atom visualizations...")
#         df = pd.read_csv(csv_path)
        
#         # Create subdirectory
#         denitros_viz_dir = os.path.join(output_dir, "denitrosated_atoms")
#         os.makedirs(denitros_viz_dir, exist_ok=True)
        
#         successful_viz = 0
#         for idx, row in df.iterrows():
#             try:
#                 name = row.get("Name", f"compound_{idx}")
#                 smi = row.get("SMILES")
                
#                 if pd.isna(smi) or not str(smi).strip():
#                     continue
                    
#                 mol = Chem.MolFromSmiles(str(smi))
#                 if mol is None:
#                     continue
                
#                 # Highlight reactive centers based on various nitrogen indices
#                 highlight_atoms = []
                
#                 # Collect all nitrogen-related indices
#                 for col in ["Secondary_Nitrogen_Index", "Tertiary_Nitrogen_Index"]:
#                     indices_str = row.get(col, "")
#                     if pd.notna(indices_str) and str(indices_str).strip():
#                         try:
#                             indices = [int(float(x.strip())) for x in str(indices_str).split(',') if x.strip()]
#                             highlight_atoms.extend([i for i in indices if 0 <= i < mol.GetNumAtoms()])
#                         except:
#                             continue
                
#                 # Generate image
#                 if highlight_atoms:
#                     # Remove duplicates
#                     highlight_atoms = list(set(highlight_atoms))
#                     img = Draw.MolToImage(mol, highlightAtoms=highlight_atoms, size=(400, 400))
#                 else:
#                     img = Draw.MolToImage(mol, size=(400, 400))
                
#                 # Clean filename
#                 safe_name = "".join(c for c in str(name) if c.isalnum() or c in (' ', '-', '_')).rstrip()
#                 filename = f"denitrosated_{safe_name}_{idx}.png"
#                 filepath = os.path.join(denitros_viz_dir, filename)
                
#                 img.save(filepath)
#                 successful_viz += 1
                
#             except Exception as e:
#                 logger.warning(f"Error visualizing denitrosated atoms for compound {idx}: {e}")
#                 continue
        
#         logger.info(f"Generated {successful_viz} denitrosated atom visualizations in {denitros_viz_dir}")
        
#     except Exception as e:
#         logger.error(f"Error in denitrosated atom visualization: {e}")
#         raise

# def run_step1(input_file, output_dir):
#     output_path = setup_output_dir(output_dir)
#     final_csv = output_path / "step1_output.csv"
#     logger.info(f"Running Rule-Based Step 1 with input: {input_file}, output: {final_csv}")
#     try:
#         process_step1(input_file, str(final_csv))
#         logger.info(f"Step 1 output saved to {final_csv}")
#     except Exception as e:
#         logger.error(f"Error in Step 1: {e}")
#         sys.exit(1)

# def run_step3(input_file, output_dir, visualize):
#     output_path = setup_output_dir(output_dir)
#     final_csv = output_path / "final_score.csv"
#     logger.info(f"Running Rule-Based Step 3 with input: {input_file}, output: {final_csv}")
#     try:
#         process_step3(input_file, str(final_csv))
#         logger.info(f"Step 3 output saved to {final_csv}")
        
#         if visualize:
#             logger.info("Generating visualizations...")
#             viz_output_dir = output_path / "visualizations"
#             viz_output_dir.mkdir(exist_ok=True)
#             visualize_nitrogen_centers(str(final_csv), str(viz_output_dir))
#             visualize_nitrosamine_products(str(final_csv), str(viz_output_dir))
#             visualize_denitrosated_atoms(str(final_csv), str(viz_output_dir))
#             logger.info(f"Visualizations saved in {viz_output_dir}")
#     except Exception as e:
#         logger.error(f"Error in Step 3: {e}")
#         sys.exit(1)

# def run_pipeline(input_file, output_dir, visualize):
#     output_path = setup_output_dir(output_dir)
#     final_csv = output_path / "rule_based_predictions.csv"
#     logger.info(f"Starting pipeline with input: {input_file}, output_dir: {output_dir}")
#     try:
#         process_rule_based(input_file, str(final_csv))
#         logger.info(f"Final output CSV saved to {final_csv}")
        
#         if visualize:
#             logger.info("Generating visualizations...")
#             viz_output_dir = output_path / "visualizations"
#             viz_output_dir.mkdir(exist_ok=True)
#             visualize_nitrogen_centers(str(final_csv), str(viz_output_dir))
#             visualize_nitrosamine_products(str(final_csv), str(viz_output_dir))
#             visualize_denitrosated_atoms(str(final_csv), str(viz_output_dir))
#             logger.info(f"Visualizations saved in {viz_output_dir}")
#     except Exception as e:
#         logger.error(f"Error in rule_based_logic: {e}")
#         sys.exit(1)

# def run_gat_predict(input_file, model_path, output_dir):
#     output_path = setup_output_dir(output_dir)
#     csv_path = output_path / "gat_predictions.csv"
#     logger.info(f"Running GAT prediction with input: {input_file}, model: {model_path}, output: {csv_path}")
#     try:
#         predict_and_visualize(input_file, model_path, output_csv=str(csv_path))
#         logger.info(f"GAT prediction saved to {csv_path} successfully")
#     except Exception as e:
#         logger.error(f"Error in GAT prediction: {e}")
#         sys.exit(1)

# def main():
#     parser = argparse.ArgumentParser(description="CLI for Rule-Based and GAT Chemical Pipeline")
#     subparsers = parser.add_subparsers(dest="command", required=True)

#     # Rule-based full pipeline
#     rule_parser = subparsers.add_parser("rule", help="Run full rule-based pipeline (assumes pKa filled if needed)")
#     rule_parser.add_argument("-i", "--input", required=True, help="Path to input CSV")
#     rule_parser.add_argument("-o", "--output-dir", default="data", help="Output directory")
#     rule_parser.add_argument("--visualize", action="store_true", help="Generate visualizations")

#     # Rule-based Step 1
#     step1_parser = subparsers.add_parser("rule-step1", help="Run rule-based Step 1 (identify nitrogens, add empty pKa, 2D)")
#     step1_parser.add_argument("-i", "--input", required=True, help="Path to input CSV (Name|SMILES|Ground-truth)")
#     step1_parser.add_argument("-o", "--output-dir", default="data", help="Output directory")

#     # Rule-based Step 3
#     step3_parser = subparsers.add_parser("rule-step3", help="Run rule-based Step 3 (compute scores from filled CSV)")
#     step3_parser.add_argument("-i", "--input", required=True, help="Path to filled CSV from Step 1")
#     step3_parser.add_argument("-o", "--output-dir", default="data", help="Output directory")
#     step3_parser.add_argument("--visualize", action="store_true", help="Generate extra visualizations")

#     # GAT prediction
#     gat_parser = subparsers.add_parser("gat", help="Run GAT prediction")
#     gat_parser.add_argument("-i", "--input", required=True, help="Path to input CSV")
#     gat_parser.add_argument("-m", "--model", required=True, help="Path to trained model file")
#     gat_parser.add_argument("-o", "--output-dir", default="data", help="Directory to save output files (default: data/)")
    
#     args = parser.parse_args()

#     if args.command == "rule":
#         validate_input_file(args.input, args.command)
#         run_pipeline(args.input, args.output_dir, args.visualize)
#     elif args.command == "rule-step1":
#         validate_input_file(args.input, args.command)
#         run_step1(args.input, args.output_dir)
#     elif args.command == "rule-step3":
#         validate_input_file(args.input, args.command)
#         run_step3(args.input, args.output_dir, args.visualize)
#     elif args.command == "gat":
#         validate_input_file(args.input, args.command)
#         run_gat_predict(args.input, args.model, args.output_dir)
#     else:
#         parser.print_help()

# if __name__ == "__main__":
#     main()