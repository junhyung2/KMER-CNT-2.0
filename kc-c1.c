#include <stdio.h>
#include <stdint.h>
#include <time.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <zlib.h>
#include "ketopt.h" // command-line argument parser

#include "kseq.h" // FASTA/Q parser
KSEQ_INIT(gzFile, gzread)

#include "khashl.h" // hash table
KHASHL_MAP_INIT(, kc_c1_t, kc_c1, uint64_t, uint32_t, kh_hash_uint64, kh_eq_generic)

const unsigned char seq_nt4_table[256] = { // translate ACGT to 0123
	0, 1, 2, 3,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4
};

static void count_seq(kc_c1_t *h, int k, int len, char *seq) // insert k-mers in $seq to hash table $h
{
	int i, l;
	uint64_t x[2], mask = (1ULL<<k*2) - 1, shift = (k - 1) * 2;
	for (i = l = 0, x[0] = x[1] = 0; i < len; ++i) {
		int absent, c = seq_nt4_table[(uint8_t)seq[i]];
		if (c < 4) { // not an "N" base
			x[0] = (x[0] << 2 | c) & mask;                  // forward strand
			x[1] = x[1] >> 2 | (uint64_t)(3 - c) << shift;  // reverse strand
			if (++l >= k) { // we find a k-mer
				khint_t itr;
				uint64_t y = x[0] < x[1]? x[0] : x[1];
				itr = kc_c1_put(h, y, &absent); // only add one strand!
				if (absent) kh_val(h, itr) = 0;
				++kh_val(h, itr);
			}
		} else l = 0, x[0] = x[1] = 0; // if there is an "N", restart
	}
}

static kc_c1_t *count_file(const char *fn, int k)
{
	gzFile fp;
	kseq_t *ks;
	kc_c1_t *h;
	if ((fp = gzopen(fn, "r")) == 0) return 0;
	ks = kseq_init(fp);
	h = kc_c1_init();
	while (kseq_read(ks) >= 0)
		count_seq(h, k, ks->seq.l, ks->seq.s);
	kseq_destroy(ks);
	gzclose(fp);
	return h;
}

static void decode_kmer(uint64_t x, int k, char *buf)
{
	int i;
	for (i = k - 1; i >= 0; --i) {
		buf[i] = "ACGT"[x & 3];
		x >>= 2;
	}
	buf[k] = '\0';
}

static void print_kmers(FILE *fp, const kc_c1_t *h, int kmer_len, int min_abundance)
{
	khint_t k;
	char buf[64];
	for (k = 0; k < kh_end(h); ++k) {
		if (kh_exist(h, k) && kh_val(h, k) >= min_abundance) {
			decode_kmer(kh_key(h, k), kmer_len, buf);
			fprintf(fp, "%s\t%u\n", buf, kh_val(h, k));
		}
	}
}

int main(int argc, char *argv[])
{
	kc_c1_t *h;
	int c, k = 31, abundance = 1;
	ketopt_t o = KETOPT_INIT;
	time_t now;
	struct tm *t;
	char filename[256];
	FILE *fp;

	while ((c = ketopt(&o, argc, argv, 1, "k:a:", 0)) >= 0) {
		if (c == 'k') k = atoi(o.arg);
		else if (c == 'a') abundance = atoi(o.arg);
	}
	if (argc - o.ind < 1) {
		fprintf(stderr, "Usage: kc-c1 [-k %d] [-a %d] <in.fa>\n", k, abundance);
		return 1;
	}

	// Create output directory
	mkdir("output-kc-c1", 0755);

	// Generate filename with current date/time
	now = time(NULL);
	t = localtime(&now);
	snprintf(filename, sizeof(filename), "output-kc-c1/output_%02d%02d_%02d%02d.txt",
		t->tm_mon + 1, t->tm_mday, t->tm_hour, t->tm_min);

	// Open output file
	fp = fopen(filename, "w");
	if (!fp) {
		fprintf(stderr, "Error: cannot open %s\n", filename);
		return 1;
	}

	// Write header with parameters
	fprintf(fp, "# k=%d, abundance_min=%d\n", k, abundance);

	h = count_file(argv[o.ind], k);
	print_kmers(fp, h, k, abundance);
	fclose(fp);
	fprintf(stderr, "Output written to: %s\n", filename);
	kc_c1_destroy(h);
	return 0;
}
