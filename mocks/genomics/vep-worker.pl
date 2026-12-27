#!/usr/bin/env perl
# Keeps the Variant Effect Predictor of Ensembl loaded. Each line of the input is a request in JSON, each line of the output its answer:
#   {"format": "hgvs" or "ensembl", "input": [...]}  ->  {"results": [...], "warnings": [...]}, computed by VEP
#   {"sequence": [chromosome, start, end, strand]}   ->  {"length": length of the chromosome, "sequence": "..."}
# VEP reads the HGVS notation only with the database of Ensembl. Here its parser finds the sequences in the FASTA file, and the
# transcripts in the GTF file.
use strict; use warnings;
use JSON; use DBI; use POSIX ();
use Bio::EnsEMBL::VEP::Runner; use Bio::EnsEMBL::VEP::Parser::HGVS; use Bio::EnsEMBL::Variation::DBSQL::VariationFeatureAdaptor;

my ($gtf, $fasta, $database) = @ARGV;
my $json = JSON->new->canonical->allow_blessed->convert_blessed;
my $db = DBI->connect("dbi:SQLite:dbname=$database", '', '', { RaiseError => 1, ReadOnly => 1 });
my $runner;

open(my $out, '>&', \*STDOUT); select($out); $| = 1; select(STDOUT);
open(STDOUT, '>&', \*STDERR);   # the messages of VEP must not mix with the answers

sub new_runner {
    return Bio::EnsEMBL::VEP::Runner->new({
        gtf => $gtf, fasta => $fasta, assembly => 'GRCh37', species => 'homo_sapiens', database => 0, delimiter => ' ', quiet => 1, no_stats => 1, @_,
        hgvs => 1, numbers => 1, protein => 1, canonical => 1, ccds => 1, symbol => 1, xref_refseq => 1, biotype => 1, buffer_size => 200,
    });
}

{
    package Restgym::Slices;
    sub fetch_by_region {
        my ($self, $system, $name) = @_;
        $name =~ s/^chr//i; $name = 'MT' if $name eq 'M';
        return ($runner->fasta_db->length($name) || 0) > 0 ? $self->{$name} ||= slice($name) : undef;
    }
    sub slice {
        my $name = shift;
        my $slice = Bio::EnsEMBL::Slice->new(
            -COORD_SYSTEM => Bio::EnsEMBL::CoordSystem->new(-NAME => 'chromosome', -RANK => 1), -START => 1, -END => $runner->fasta_db->length($name),
            -SEQ_REGION_NAME => $name, -SEQ_REGION_LENGTH => $runner->fasta_db->length($name));
        $slice->{is_fake} = 1;
        return $slice;
    }
    package Restgym::Transcripts;
    sub load {
        my ($condition, @values) = @_;
        my ($region) = @{ $db->selectall_arrayref("select g.chrom, g.start, g.end, g.canonical, t.id from transcript t join gene g on g.id = t.gene where $condition order by t.id = g.canonical desc limit 1", undef, @values) } or return;
        my ($source) = @{ $runner->get_all_AnnotationSources };
        my @found = map { $source->lazy_load_transcript($_) || () } @{ $source->_get_transcripts_by_coords(@$region[0 .. 2]) };
        return ($region->[4], map { ref $_ eq 'HASH' ? $_->{_transcript} || () : $_ } @found);
    }
    sub one { my ($id, @found) = load(@_); return (grep { defined $id && $_->stable_id eq $id } @found)[0]; }
    sub fetch_by_stable_id { return one('t.id = ?', $_[1]); }
    sub fetch_by_translation_stable_id { return one('t.protein = ?', $_[1]); }
    sub fetch_all_by_external_name { my $t = one("(',' || t.refseq || ',' like ? or t.uniprot = ?)", "%,$_[1],%", $_[1]); return [$t || ()]; }
}
{
    no warnings qw(redefine once);
    my %adaptors = (Slice => bless({}, 'Restgym::Slices'), Transcript => bless({}, 'Restgym::Transcripts'),
        VariationFeature => Bio::EnsEMBL::Variation::DBSQL::VariationFeatureAdaptor->new_fake('homo_sapiens'));
    *Bio::EnsEMBL::VEP::Parser::HGVS::get_adaptor = sub { $adaptors{ $_[2] } };
    *Bio::EnsEMBL::VEP::Parser::HGVS::new = sub { my $self = Bio::EnsEMBL::VEP::Parser::new(@_); $self->add_shortcuts(['ambiguous_hgvs']); return $self; };
    # the most likely transcript of a gene, or all of them for a change of the protein
    *Bio::EnsEMBL::Variation::DBSQL::VariationFeatureAdaptor::_get_gene_transcripts = sub {
        my ($self, $adaptor, $symbol, $all) = @_;
        my $transcript = Restgym::Transcripts::one('g.symbol = ? and g.canonical = t.id', $symbol);
        return [$transcript || ()];
    };
}

while (my $line = <STDIN>) {
    my $request = $json->decode($line);
    my $answer = eval {
        if (my $region = $request->{sequence}) {
            my ($name, $start, $end, $strand) = @$region;
            $runner = new_runner(format => 'ensembl'); $runner->init;
            my $length = $runner->fasta_db->length($name) || 0;
            return { length => $length, sequence => $length > 0 && $end >= $start ? Restgym::Slices::slice($name)->subseq($start, $end, $strand) : '' };
        }
        $runner = new_runner(format => $request->{format});
        my $results = $runner->run_rest(join("\n", @{ $request->{input} }));
        return { results => $results, warnings => [grep { !/^Setting offline mode/ } map { $_->{msg} } @{ $runner->warnings }] };
    };
    print $out $json->encode($answer || { error => "$@" }), "\n";
}
