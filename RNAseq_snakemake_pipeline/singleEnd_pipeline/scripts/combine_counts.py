import sys
import os
import argparse
import pandas

def _col_name(filepath):
    """Return batch_basename so column names carry batch information."""
    batch = os.path.basename(os.path.dirname(filepath))
    return batch + "_" + os.path.basename(filepath)

def join_telescope_tables(telescope_report_filename, data_frame):
    report = pandas.read_csv(telescope_report_filename, sep='\t', index_col=0)
    report.columns.values[0] = _col_name(telescope_report_filename)
    data_frame = pandas.concat([data_frame, report], axis=1)
    return data_frame

def join_tetranscripts_tables(tetranscripts_filename, data_frame):
    report = pandas.read_csv(tetranscripts_filename, sep='\t', index_col=0)
    report.columns.values[0] = _col_name(tetranscripts_filename)
    data_frame = pandas.concat([data_frame, report], axis=1)
    return data_frame

def join_telocal_tables(telocal_filename, data_frame):
    report = pandas.read_csv(telocal_filename, sep='\t', index_col=0)
    report.columns.values[0] = _col_name(telocal_filename)
    data_frame = pandas.concat([data_frame, report], axis=1)
    return data_frame

def annotate_telocal_outputs(annotation_file_path, data_frame):
    telocal_annt = pandas.read_csv(annotation_file_path, sep='\t')
    telocal_annt[['Chromosome', 'Coordinates', 'Strand']] = telocal_annt['chromosome:start-stop:strand'].str.split(':', expand=True)
    telocal_annt[['Start', 'Stop']] = telocal_annt['Coordinates'].str.split('-', expand=True)
    telocal_annt = telocal_annt.drop(columns=['chromosome:start-stop:strand', 'Coordinates'])
    telocal_annt['Start'] = telocal_annt['Start'].astype(int)
    telocal_annt['Stop'] = telocal_annt['Stop'].astype(int)
    data_frame = telocal_annt
    return data_frame

def join_telescope_tetranscripts_dataframes(telescope_output_data_frame, tetranscripts_output_data_frame, data_frame):
    tetranscripts_output_data_frame = tetranscripts_output_data_frame.reset_index()
    telescope_output_data_frame = telescope_output_data_frame.reset_index()
    tetranscripts_output_data_frame.iloc[:,0] = tetranscripts_output_data_frame.iloc[:,0].astype(str)
    tetranscripts_output_data_frame = tetranscripts_output_data_frame[tetranscripts_output_data_frame.iloc[:,0].str.contains("ENS")]
    for dataframe in [telescope_output_data_frame, tetranscripts_output_data_frame]:
        dataframe.columns.values[0] = 'transcript'
        dataframe.set_index('transcript', inplace=True)
        dataframe.columns = dataframe.columns.str.rsplit("-", n=1).str[0]
        dataframe.reset_index(inplace=True)
    data_frame = pandas.concat([tetranscripts_output_data_frame, telescope_output_data_frame], axis=0)
    return data_frame

def main():
    # Set up argument parser
    parser = argparse.ArgumentParser(description="Create combined count tables from Telescope report files and TEtranscripts count tables.")
    parser.add_argument("input_files", type=str, help="File containing list of absolute file paths for all samples.")
    parser.add_argument("out_dir", type=str, help="Directory for output count tables.")
    parser.add_argument("-na", "--NA_value", type=str, default="zero", choices=['zero', 'exclude'], help="How to handle NA values -- set to zero or exclude.")
    parser.add_argument("-mode", required=True, type=str, choices=['tetranscripts', 'telescope', 'telocal'], help="Generate count table from tetranscripts or telescope data.")
    parser.add_argument("--telocal_annotation", type=str, default=None, help="Path to TElocal .locInd annotation file (required for telocal mode).")
    parser.add_argument("--dsrna_annotation", type=str, default=None, help="Path to TElocal dsRNA annotation CSV file (required for telocal mode).")
    args = parser.parse_args()

    # Initialize dataframes
    telescope_output_data_frame = pandas.DataFrame()
    tetranscripts_output_data_frame = pandas.DataFrame()
    telocal_output_data_frame = pandas.DataFrame()
    telocal_annt_output_data_frame = pandas.DataFrame()
    
    # Process input files
    with open(args.input_files) as file_list:
        for filename in file_list:
            filename = filename.rstrip()
            if filename.endswith('TE_counts.tsv'):
                telescope_output_data_frame = join_telescope_tables(filename, telescope_output_data_frame)
            elif filename.endswith('tetranscripts.cntTable'):
                tetranscripts_output_data_frame = join_tetranscripts_tables(filename, tetranscripts_output_data_frame)
            elif filename.endswith('telocal.cntTable'):
                telocal_output_data_frame = join_telocal_tables(filename, telocal_output_data_frame)

    # Process and write output based on mode
    if args.mode == "telescope":
        output_path = os.path.join(args.out_dir, "telescope_counts.tsv")
        # Initialize the combined data frame
        combined_data_frame = pandas.DataFrame()
        # Combine the dataframes
        combined_data_frame = join_telescope_tetranscripts_dataframes(telescope_output_data_frame, tetranscripts_output_data_frame, combined_data_frame)
        # Process and write output
        combined_data_frame = combined_data_frame.rename(columns={'transcript' : ''})
        if args.NA_value == "exclude":
            combined_data_frame = combined_data_frame.dropna()
        combined_data_frame.to_csv(output_path, sep='\t', index=False, na_rep=0)

    elif args.mode == "tetranscripts":
        output_path = os.path.join(args.out_dir, "tetranscripts_counts.tsv")
        # Process tetranscripts output
        tetranscripts_output_data_frame.reset_index(inplace=True)
        tetranscripts_output_data_frame.columns.values[0] = ''
        tetranscripts_output_data_frame.columns = tetranscripts_output_data_frame.columns.str.rsplit("-", n=1).str[0]
        if args.NA_value == "exclude":
            tetranscripts_output_data_frame = tetranscripts_output_data_frame.dropna()
        tetranscripts_output_data_frame.to_csv(output_path, sep='\t', index=False, na_rep=0)
    
    elif args.mode == "telocal":
        output_path = os.path.join(args.out_dir, "telocal_counts.tsv")
        annt_output_path = os.path.join(args.out_dir, "telocal_counts_annotated.tsv")
        # Process telocal output
        telocal_output_data_frame.reset_index(inplace=True)
        telocal_output_data_frame.columns.values[0] = ''
        telocal_output_data_frame.columns = telocal_output_data_frame.columns.str.rsplit("-", n=1).str[0]
        if args.NA_value == "exclude":
            telocal_output_data_frame = telocal_output_data_frame.dropna()
        telocal_output_data_frame.to_csv(output_path, sep='\t', index=False, na_rep=0)

        # Annotate telocal outputs
        if not args.telocal_annotation:
            sys.exit("Error: --telocal_annotation is required for telocal mode.")
        telocal_annt_output_data_frame = annotate_telocal_outputs(args.telocal_annotation, telocal_annt_output_data_frame)
        telocal_output_data_frame.rename(columns={telocal_output_data_frame.columns[0]: "transcript"}, inplace=True)
        telocal_output_data_frame[['TE', 'Subfamily', 'Family', 'Class']] = telocal_output_data_frame['transcript'].str.split(":", expand=True)
        telocal_combined_data_frame = pandas.merge(telocal_output_data_frame, telocal_annt_output_data_frame)
        
        # Add in the dsRNA annotations
        if not args.dsrna_annotation:
            sys.exit("Error: --dsrna_annotation is required for telocal mode.")
        dsRNA_annotation_data_frame = pandas.read_csv(args.dsrna_annotation)
        IR_annotation_dict = dict(zip(dsRNA_annotation_data_frame['TE'], dsRNA_annotation_data_frame['IR_annotation']))
        IR_ID_dict = dict(zip(dsRNA_annotation_data_frame['TE'], dsRNA_annotation_data_frame['IR_ID']))
        telocal_combined_data_frame['IR_annotation'] = telocal_combined_data_frame['TE'].map(IR_annotation_dict)
        telocal_combined_data_frame['IR_ID'] = telocal_combined_data_frame['TE'].map(IR_ID_dict)

        # Write output
        telocal_combined_data_frame.to_csv(annt_output_path, sep='\t', index=False)

    else:
        print("Error! Mode not recognized. Please use tetranscripts, telescope, or telocal.")
        sys.exit()

if __name__ == "__main__":
    main()