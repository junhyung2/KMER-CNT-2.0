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
KHASHL_MAP_INIT(, kc_c2_t, kc_c2, uint64_t, uint32_t, kh_hash_uint64, kh_eq_generic)

#define CALLOC(ptr, len) ((ptr) = (__typeof__(ptr))calloc((len), sizeof(*(ptr))))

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

typedef struct {
	int p;
	kc_c2_t **h;
} kc_c2x_t;

static kc_c2x_t *c2x_init(int p)
{
	int i;
	kc_c2x_t *h;
	CALLOC(h, 1);
	CALLOC(h->h, 1<<p);
	h->p = p;
	for (i = 0; i < 1<<p; ++i)
		h->h[i] = kc_c2_init();
	return h;
}

static inline void c2x_insert(kc_c2x_t *h, uint64_t y) // insert a k-mer $y to hash table $h
{
	int absent, pre = y & ((1<<h->p) - 1);
	kc_c2_t *g = h->h[pre];
	khint_t k;
	k = kc_c2_put(g, y >> h->p, &absent);
	if (absent) kh_val(g, k) = 0;
	++kh_val(g, k);
}

static void count_seq(kc_c2x_t *h, int k, int len, char *seq) // insert k-mers in $seq to hash table $h
{
	int i, l;
	uint64_t x[2], mask = (1ULL<<k*2) - 1, shift = (k - 1) * 2;
	for (i = l = 0, x[0] = x[1] = 0; i < len; ++i) {
		int c = seq_nt4_table[(uint8_t)seq[i]];
		if (c < 4) { // not an "N" base
			x[0] = (x[0] << 2 | c) & mask;                  // forward strand
			x[1] = x[1] >> 2 | (uint64_t)(3 - c) << shift;  // reverse strand
			if (++l >= k) { // we find a k-mer
				uint64_t y = x[0] < x[1]? x[0] : x[1];
				c2x_insert(h, y);
			}
		} else l = 0, x[0] = x[1] = 0; // if there is an "N", restart
	}
}

static kc_c2x_t *count_file(const char *fn, int k, int p)
{
	gzFile fp;
	kseq_t *ks;
	kc_c2x_t *h;
	if ((fp = gzopen(fn, "r")) == 0) return 0;
	ks = kseq_init(fp);
	h = c2x_init(p);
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

static void print_kmers(FILE *fp, const kc_c2x_t *h, int kmer_len, int min_abundance)
{
	khint_t k;
	char buf[64];
	int i;
	for (i = 0; i < 1<<h->p; ++i) {
		kc_c2_t *g = h->h[i];
		for (k = 0; k < kh_end(g); ++k) {
			if (kh_exist(g, k) && kh_val(g, k) >= (uint32_t)min_abundance) {
				uint64_t kmer = (kh_key(g, k) << h->p) | i;
				decode_kmer(kmer, kmer_len, buf);
				fprintf(fp, "%s\t%u\n", buf, kh_val(g, k));
			}
		}
	}
}

int main(int argc, char *argv[])
{
	kc_c2x_t *h;
	int i, c, k = 31, p = 10, abundance = 1;
	ketopt_t o = KETOPT_INIT;
	time_t now;
	struct tm *t;
	char filename[256];
	FILE *fp;

	while ((c = ketopt(&o, argc, argv, 1, "k:p:a:", 0)) >= 0) {
		if (c == 'k') k = atoi(o.arg);
		else if (c == 'p') p = atoi(o.arg);
		else if (c == 'a') abundance = atoi(o.arg);
	}
	if (argc - o.ind < 1) {
		fprintf(stderr, "Usage: kc-c2 [-k %d] [-p %d] [-a %d] <in.fa>\n", k, p, abundance);
		return 1;
	}

	mkdir("output-kc-c2", 0755);
	now = time(NULL);
	t = localtime(&now);
	snprintf(filename, sizeof(filename), "output-kc-c2/output_%02d%02d_%02d%02d.txt",
		t->tm_mon + 1, t->tm_mday, t->tm_hour, t->tm_min);

	fp = fopen(filename, "w");
	if (!fp) {
		fprintf(stderr, "Error: cannot open %s\n", filename);
		return 1;
	}
	fprintf(fp, "# k=%d, abundance_min=%d\n", k, abundance);

	h = count_file(argv[o.ind], k, p);
	print_kmers(fp, h, k, abundance);
	fclose(fp);
	fprintf(stderr, "Output written to: %s\n", filename);

	for (i = 0; i < 1<<p; ++i)
		kc_c2_destroy(h->h[i]);
	free(h->h); free(h);
	return 0;
}
