#! /usr/bin/env perl
#
# The StabilityPrediction application.
#

use Bio::KBase::AppService::AppScript;
use Bio::KBase::AppService::AppConfig qw(application_backend_dir);
use strict;
use Data::Dumper;
use Cwd;
use File::Basename;
use File::Path qw(remove_tree);

my $script = Bio::KBase::AppService::AppScript->new(\&seqPred, \&preflight);

$script->run(\@ARGV);

# Count standard AA residues (unique chain:resseq:icode) from ATOM records.
# - Ignores HETATM, waters, ligands.
# - Keeps only altLoc = ' ' or 'A' (primary conformer).
# - Collapses duplicates across atoms in the same residue.
sub count_pdb_residues {
    my ($pdb_path) = @_;
    open my $fh, '<', $pdb_path or die "Cannot open $pdb_path: $!";

    my %std = map { $_ => 1 } qw(
        ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET
        PHE PRO SER THR TRP TYR VAL
    );

    my %seen_res;          # key: "chain:resseq:icode" -> 1
    my %first_alt_for_res; # track if we've already accepted a primary altLoc for a residue

    while (my $line = <$fh>) {
        next unless length($line) >= 27;           # ensure columns exist
        next unless substr($line, 0, 4) eq 'ATOM'; # only ATOM records

        my $altLoc  = substr($line, 16, 1);                  # col 17
        my $resName = substr($line, 17, 3); $resName =~ s/\s+//g;  # cols 18-20
        my $chainID = substr($line, 21, 1); $chainID =~ s/\s+//g;  # col 22
        my $resSeq  = substr($line, 22, 4); $resSeq  =~ s/\s+//g;  # cols 23-26
        my $iCode   = substr($line, 26, 1); $iCode   =~ s/\s+//g;  # col 27

        next unless $std{$resName};  # only standard amino acids
        my $key = join(':', $chainID, $resSeq, $iCode);

        # Accept only primary conformer per residue (blank or 'A')
        # If we've already accepted a primary for this residue, skip others.
        if ($altLoc ne ' ' && $altLoc ne 'A') {
            next unless $first_alt_for_res{$key};  # only allow if primary already seen (we ignore non-primary)
            next;                                  # in practice, we just skip non-primary entirely
        } else {
            $first_alt_for_res{$key} ||= 1;        # mark primary as seen
        }

        $seen_res{$key} = 1;
    }
    close $fh;

    return scalar keys %seen_res;
}

sub preflight
{
    my($app, $app_def, $raw_params, $params) = @_;

    # set temp directory
    my $tmp_dir = $params->{_tmpdir};
    $tmp_dir //= getcwd . "/tmp.$$";
    mkdir($tmp_dir) or die "Failed to make temp directory\n";

    # initialize PDB file to use
    my $pdbFile;

    # If no PDB file and no PDB ID is provided, kill process as we 
    # need to compute on something.  
    if ( $params->{pdb_id} eq "" and $params->{pdb} eq "" ) {
        die "PDB ID or PDB File must be provided";
    }

    # if both PDB file and PDB ID are provided, kill process as we
    # compute on one or the other.
    # currently not planning on supporting batch PDB files
    if ( $params->{pdb_id} ne "" and $params->{pdb} ne "" ) {
        die "PDB ID and PDB File both provided, must provide one or the other";
    }

    # if a PDB ID is provided
    #   Download the PDB file from PDBBank
    #   Set the PDB file
    if ( $params->{pdb_id} ne "" ) {
        $pdbFile = $tmp_dir . "/" . $params->{pdb_id} . ".pdb";
        # initialize the return code to 0
        my $rc = 0;
        # download file
        $rc = system("curl", "-o", $pdbFile, "https://files.rcsb.org/download/" . $params->{pdb_id} . ".pdb");
        # if download failed, output error and exit
        die "Failure downloading PDB file" if $rc != 0;
    # otherwise, set the PDB file from the one provided from 
    #   the workspace
    } else {
        $pdbFile = $tmp_dir . "/" . basename($params -> {pdb});
        my $rc = system("p3-cp", "ws:" . $params->{pdb}, $pdbFile);
        die "Failure copying PDB file" if $rc != 0;
    }

    # base runtime on the number of residues in the PDB and number
    # of sequences to produce
    # added a few buffers for better fitment
    my $res = count_pdb_residues($pdbFile);

    # runtime and memory requirements based on timed test runs
    # preducting runtimes less than 15 minutes can be shorter
    # than they actually are by roughly 20%.  Usually only by a
    # minute or so.  Set a 15 minute minimum.
    my $cSeq = $params->{num_seq_per_target};
    my $runtime = (($res/10.6831)*$cSeq + 7.6034/$res) * 1.3;
    if ( $runtime < 900 ){
        $runtime = 900;
    }

    # CPU is fixed to 32, not sure how to change it
    # Memory never exceeded 2.6GB in the largest test
    my $cpuReq = 32;
    my $memReq = 16;

    # set CPU, memory requirements, and runtime
    # CPU = 8 is optimal based on rough testing 
    #   for epistatic mode
    return { cpu => $cpuReq, memory => $memReq . "G", runtime => int($runtime) };
}

# Converts a numpy array binary output to tsv
# input is the name of a file containing the numpy array
# function writes a tsv file with the same basename as the 
# numpy array file.  
sub convertNpyArr {
    # get file in name
    my ($fIn) = @_;
    # get file out name
    my $fout = $fIn;
    $fout =~ s/\.npy$//;
    $fout = $fout . ".tsv";
    # run a python one liner to convert the file
    system(
        "python", 
        "-c", 
        "import numpy as np; np.savetxt(\"$fout\", np.load(\"$fIn\"), delimiter=\"\\t\", fmt=\"%s\")"
    );# == 0 or die "Failed to convert $fIn to $fout";
}

sub seqPred
{
    my($app, $app_def, $raw_params, $params) = @_;

    # set temp directory
    my $tmp_dir = $params->{_tmpdir};
    $tmp_dir //= getcwd . "/tmp.$$";
    mkdir($tmp_dir) or die "Failed to make temp directory\n";

    # initialize PDB file to use
    my $pdbFile;

    # If no PDB file and no PDB ID is provided, kill process as we 
    # need to compute on something.  
    if ( $params->{pdb_id} eq "" and $params->{pdb} eq "" ) {
        die "PDB ID or PDB File must be provided";
    }

    # if both PDB file and PDB ID are provided, kill process as we
    # compute on one or the other.
    # currently not planning on supporting batch PDB files
    if ( $params->{pdb_id} ne "" and $params->{pdb} ne "" ) {
        die "PDB ID and PDB File both provided, must provide one or the other";
    }

    # if a PDB ID is provided
    #   Set the PDB file name from downloaded file in preflight
    if ( $params->{pdb_id} ne "" ) {
        $pdbFile = $tmp_dir . "/" . $params->{pdb_id} . ".pdb";
        my $rc = 0;
        # download file
        $rc = system("curl", "-o", $pdbFile, "https://files.rcsb.org/download/" . $params->{pdb_id} . ".pdb");
        # if download failed, output error and exit
        die "Failure downloading PDB file" if $rc != 0;
    # otherwise, set the PDB file from the one provided from 
    #   the workspace
    } else {
        $pdbFile = $tmp_dir . "/" . basename($params -> {pdb});
        my $rc = system("p3-cp", "ws:" . $params->{pdb}, $pdbFile);
        die "Failure copying PDB file" if $rc != 0;
    }

    # define number of threads
    my $threads = $ENV{P3_ALLOCATED_CPU} // 1;

    # get the location of the ProteinMPNN directory 
    # and model locations
    # my $scrDir = "/nfs/ml_lab/projects/ml_lab/mnguyen/BV-BRC_Service/ProteinMPNN/";
    # my $modLocs = "/nfs/ml_lab/projects/ml_lab/mnguyen/BV-BRC_Service/ProteinMPNN/";
    # my $scrDir = application_backend_dir . "/ProteinMPNN/";
    # my $modLocs = application_backend_dir . "/ProteinMPNN/";
    my $scrDir = "/opt/patric-common/runtime/ProteinMPNN/github/";
    my $modLocs = "/opt/patric-common/runtime/ProteinMPNN/github/";

    # if we are running CA only models, append the CA only model
    # directory
    # else if soluble models, append the location of those models
    # otherwise use the vanilla models
    # ca_only takes precedence over use_soluble_model: ProteinMPNN ships
    # no CA-only soluble weights, and the CA-only model cannot load the
    # full-backbone soluble weights.
    if ( $params->{ca_only} ) {
        if ( $params->{use_soluble_model} ) {
            print STDERR "ca_only and use_soluble_model are both set; no CA-only soluble weights exist, so ca_model_weights are used and use_soluble_model is ignored\n";
        }
        $modLocs = $modLocs . "ca_model_weights";
    } elsif ( $params->{use_soluble_model} ) {
        $modLocs = $modLocs . "soluble_model_weights";
    } else {
        $modLocs = $modLocs . "vanilla_model_weights";
    }

    # create an output directory
    my $outDir = $tmp_dir . "/out/";
    mkdir($outDir) or die "Could not make output directory: ".$outDir;
    # initialize the return code to 0

    ###
    # build command
    ###
    my @cmd = (
        "env", "CUDA_VISIBLE_DEVICES=", 
        "ProteinMPNN",
        # "python", $scrDir . "protein_mpnn_run.py", 
        "--path_to_model_weights", $modLocs, 
        "--model_name", $params->{model_name}, 
        "--save_score", "1", 
        "--save_probs", "1", 
        "--backbone_noise", $params->{backbone_noise},
        "--num_seq_per_target", $params->{num_seq_per_target},
        "--batch_size", $params->{batch_size},
        "--sampling_temp", $params->{sampling_temp},
        "--omit_AAs", $params->{omit_AAs},
        "--pssm_multi", $params->{pssm_multi},
        "--out_folder", $outDir,
        "--pdb_path", $pdbFile,
    );

    # if we are doing PDB chains, specify it
    if ( $params->{pdb_path_chains} ne "" ) {
        push @cmd, "--pdb_path_chains", $params->{pdb_path_chains};
    }
    # if we are doing CA only models, specify it
    if ( $params->{ca_only} ) {
        push @cmd, "--ca_only";
    }
    # if we are doing soluble models, specify it (never with ca_only, see
    # the weight selection above).
    if ( $params->{use_soluble_model} && !$params->{ca_only} ) {
        push @cmd, "--use_soluble_model";
    }

    # get tthe appropriate location of the python directories and
    # add to the PATH variable
    # currently does also point to ThermoMPNN, but need to add 
    # ProteinMPNN once it's added
    # $ENV{PATH} = "/opt/patric-common/runtime/ThermoMPNN-D/github:/opt/patric-common/runtime/ThermoMPNN-D/conda/bin:$ENV{PATH}";

    my $rc = 0;
    ###
    # Run command
    ###
    $rc = system(@cmd);

    my $cmnd = join(' ', @cmd);

    die "Failure running ProteinMPNN-D: ". $cmnd if $rc != 0;

    # get the basename for the PDB file
    my $base = basename($pdbFile);
    $base =~ s/\.pdb$//;
    $base = $base . ".npz";
    convertNpyArr($outDir."probs/".$base);
    convertNpyArr($outDir."scores/".$base);
    $base =~ s/\.npz$//;
    $base = $base;

    # run mafft
    open my $out, '>', "$outDir/seqs/$base.fasta" or die "Cannot open output: $!";
    open my $in,  '-|', "mafft", "$outDir/seqs/$base.fa" or die "Cannot run mafft: $!";
    print $out $_ while <$in>;
    close $in;
    close $out;

    # get the result folder from the app specs
    my $folder = $app->result_folder();

    # copy the output directory to the user Workspace
    $rc = system("p3-cp", "-r", "-f", "-m", "fasta=aligned_protein_fasta", "-m", "tsv=tsv", "-m", "fa=feature_protein_fasta", $outDir, "ws:".$params->{output_path}."/.".$params->{output_file});
    # cleanup temp directory
    $rc = remove_tree($tmp_dir);
}
