/**
 * Standalone Huffman File Compressor & Decompressor
 *
 * Compile: gcc -O2 -Wall -Wextra huffman.c -o huffman
 * Usage:
 *   ./huffman c <input_file> <compressed_file>
 *   ./huffman d <compressed_file> <restored_file>
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define ALPHABET_SIZE 256
#define MAGIC_HEADER  "HUF1"

/* =========================================================================
 * DATA STRUCTURES
 * ========================================================================= */

typedef struct Node {
    uint8_t symbol;
    uint64_t freq;
    struct Node *left;
    struct Node *right;
} Node;

typedef struct {
    Node **array;
    size_t size;
    size_t capacity;
} MinHeap;

typedef struct {
    uint32_t bits;   /* Stores up to 32-bit Huffman code */
    uint8_t length;  /* Number of valid bits in code */
} HuffCode;

typedef struct {
    FILE *fp;
    uint8_t buffer;
    int bit_count;
} BitStream;

/* =========================================================================
 * BITSTREAM I/O (Bit-level reading and writing)
 * ========================================================================= */

void bitstream_init(BitStream *bs, FILE *fp) {
    bs->fp = fp;
    bs->buffer = 0;
    bs->bit_count = 0;
}

void bitstream_write_bit(BitStream *bs, int bit) {
    bs->buffer = (bs->buffer << 1) | (bit & 1);
    bs->bit_count++;
    if (bs->bit_count == 8) {
        fputc(bs->buffer, bs->fp);
        bs->buffer = 0;
        bs->bit_count = 0;
    }
}

void bitstream_write_byte(BitStream *bs, uint8_t byte) {
    for (int i = 7; i >= 0; i--) {
        bitstream_write_bit(bs, (byte >> i) & 1);
    }
}

void bitstream_flush(BitStream *bs) {
    if (bs->bit_count > 0) {
        bs->buffer <<= (8 - bs->bit_count);
        fputc(bs->buffer, bs->fp);
        bs->buffer = 0;
        bs->bit_count = 0;
    }
}

int bitstream_read_bit(BitStream *bs) {
    if (bs->bit_count == 0) {
        int ch = fgetc(bs->fp);
        if (ch == EOF) return -1;
        bs->buffer = (uint8_t)ch;
        bs->bit_count = 8;
    }
    bs->bit_count--;
    return (bs->buffer >> bs->bit_count) & 1;
}

int bitstream_read_byte(BitStream *bs, uint8_t *out_byte) {
    uint8_t val = 0;
    for (int i = 0; i < 8; i++) {
        int bit = bitstream_read_bit(bs);
        if (bit < 0) return -1;
        val = (val << 1) | (uint8_t)bit;
    }
    *out_byte = val;
    return 0;
}

/* =========================================================================
 * MIN-HEAP & HUFFMAN TREE OPERATIONS
 * ========================================================================= */

Node *node_create(uint8_t symbol, uint64_t freq, Node *left, Node *right) {
    Node *n = (Node *)malloc(sizeof(Node));
    if (!n) {
        perror("Memory allocation failed");
        exit(EXIT_FAILURE);
    }
    n->symbol = symbol;
    n->freq = freq;
    n->left = left;
    n->right = right;
    return n;
}

void tree_free(Node *root) {
    if (!root) return;
    tree_free(root->left);
    tree_free(root->right);
    free(root);
}

MinHeap *heap_create(size_t capacity) {
    MinHeap *h = (MinHeap *)malloc(sizeof(MinHeap));
    h->array = (Node **)malloc(capacity * sizeof(Node *));
    h->size = 0;
    h->capacity = capacity;
    return h;
}

void heap_swap(Node **a, Node **b) {
    Node *tmp = *a;
    *a = *b;
    *b = tmp;
}

void heapify_down(MinHeap *h, size_t idx) {
    size_t smallest = idx;
    size_t left = 2 * idx + 1;
    size_t right = 2 * idx + 2;

    if (left < h->size && h->array[left]->freq < h->array[smallest]->freq)
        smallest = left;
    if (right < h->size && h->array[right]->freq < h->array[smallest]->freq)
        smallest = right;

    if (smallest != idx) {
        heap_swap(&h->array[idx], &h->array[smallest]);
        heapify_down(h, smallest);
    }
}

void heap_insert(MinHeap *h, Node *node) {
    size_t i = h->size++;
    h->array[i] = node;

    while (i > 0) {
        size_t parent = (i - 1) / 2;
        if (h->array[i]->freq < h->array[parent]->freq) {
            heap_swap(&h->array[i], &h->array[parent]);
            i = parent;
        } else {
            break;
        }
    }
}

Node *heap_extract_min(MinHeap *h) {
    if (h->size == 0) return NULL;
    Node *min_node = h->array[0];
    h->array[0] = h->array[--h->size];
    heapify_down(h, 0);
    return min_node;
}

Node *build_huffman_tree(const uint64_t freq[ALPHABET_SIZE]) {
    MinHeap *h = heap_create(ALPHABET_SIZE);

    for (int i = 0; i < ALPHABET_SIZE; i++) {
        if (freq[i] > 0) {
            heap_insert(h, node_create((uint8_t)i, freq[i], NULL, NULL));
        }
    }

    if (h->size == 0) {
        free(h->array);
        free(h);
        return NULL;
    }

    /* Edge case: file contains only one unique byte value */
    if (h->size == 1) {
        Node *only = heap_extract_min(h);
        Node *root = node_create(0, only->freq, only, NULL);
        free(h->array);
        free(h);
        return root;
    }

    while (h->size > 1) {
        Node *left = heap_extract_min(h);
        Node *right = heap_extract_min(h);
        Node *parent = node_create(0, left->freq + right->freq, left, right);
        heap_insert(h, parent);
    }

    Node *root = heap_extract_min(h);
    free(h->array);
    free(h);
    return root;
}

void generate_codes(const Node *root, HuffCode codes[ALPHABET_SIZE], uint32_t path, uint8_t depth) {
    if (!root) return;

    if (!root->left && !root->right) {
        codes[root->symbol].bits = path;
        codes[root->symbol].length = depth > 0 ? depth : 1;
        return;
    }

    generate_codes(root->left, codes, (path << 1), depth + 1);
    generate_codes(root->right, codes, (path << 1) | 1, depth + 1);
}

/* =========================================================================
 * TREE SERIALIZATION (Stores tree structure in compressed header)
 * ========================================================================= */

void serialize_tree(const Node *root, BitStream *bs) {
    if (!root) return;

    if (!root->left && !root->right) {
        bitstream_write_bit(bs, 1);
        bitstream_write_byte(bs, root->symbol);
    } else {
        bitstream_write_bit(bs, 0);
        serialize_tree(root->left, bs);
        serialize_tree(root->right, bs);
    }
}

Node *deserialize_tree(BitStream *bs) {
    int flag = bitstream_read_bit(bs);
    if (flag < 0) return NULL;

    if (flag == 1) {
        uint8_t sym = 0;
        if (bitstream_read_byte(bs, &sym) < 0) return NULL;
        return node_create(sym, 0, NULL, NULL);
    }

    Node *left = deserialize_tree(bs);
    Node *right = deserialize_tree(bs);
    return node_create(0, 0, left, right);
}

/* =========================================================================
 * COMPRESSION & DECOMPRESSION PIPELINES
 * ========================================================================= */

int compress_file(const char *in_path, const char *out_path) {
    FILE *in = fopen(in_path, "rb");
    if (!in) {
        perror("Failed to open input file");
        return -1;
    }

    uint64_t freq[ALPHABET_SIZE] = {0};
    uint64_t total_bytes = 0;
    int ch;

    while ((ch = fgetc(in)) != EOF) {
        freq[(uint8_t)ch]++;
        total_bytes++;
    }

    FILE *out = fopen(out_path, "wb");
    if (!out) {
        perror("Failed to open output file");
        fclose(in);
        return -1;
    }

    /* Write magic bytes and original uncompressed size */
    fwrite(MAGIC_HEADER, 1, 4, out);
    fwrite(&total_bytes, sizeof(uint64_t), 1, out);

    if (total_bytes == 0) {
        fclose(in);
        fclose(out);
        printf("Compressed empty file successfully.\n");
        return 0;
    }

    Node *root = build_huffman_tree(freq);
    HuffCode codes[ALPHABET_SIZE] = {0};
    generate_codes(root, codes, 0, 0);

    BitStream bs;
    bitstream_init(&bs, out);

    /* Embed tree into header */
    serialize_tree(root, &bs);

    /* Rewind input and write encoded bit sequences */
    rewind(in);
    while ((ch = fgetc(in)) != EOF) {
        HuffCode hc = codes[(uint8_t)ch];
        for (int i = hc.length - 1; i >= 0; i--) {
            bitstream_write_bit(&bs, (hc.bits >> i) & 1);
        }
    }

    bitstream_flush(&bs);

    long compressed_size = ftell(out);
    double ratio = (1.0 - ((double)compressed_size / (double)total_bytes)) * 100.0;

    printf("Original size   : %llu bytes\n", (unsigned long long)total_bytes);
    printf("Compressed size : %ld bytes\n", compressed_size);
    printf("Space savings   : %.2f%%\n", ratio);

    tree_free(root);
    fclose(in);
    fclose(out);
    return 0;
}

int decompress_file(const char *in_path, const char *out_path) {
    FILE *in = fopen(in_path, "rb");
    if (!in) {
        perror("Failed to open compressed file");
        return -1;
    }

    char magic[5] = {0};
    if (fread(magic, 1, 4, in) != 4 || strcmp(magic, MAGIC_HEADER) != 0) {
        fprintf(stderr, "Error: Invalid or corrupted Huffman archive.\n");
        fclose(in);
        return -1;
    }

    uint64_t total_bytes = 0;
    if (fread(&total_bytes, sizeof(uint64_t), 1, in) != 1) {
        fprintf(stderr, "Error: Truncated header.\n");
        fclose(in);
        return -1;
    }

    FILE *out = fopen(out_path, "wb");
    if (!out) {
        perror("Failed to open output file");
        fclose(in);
        return -1;
    }

    if (total_bytes == 0) {
        fclose(in);
        fclose(out);
        printf("Decompressed empty file successfully.\n");
        return 0;
    }

    BitStream bs;
    bitstream_init(&bs, in);

    Node *root = deserialize_tree(&bs);
    if (!root) {
        fprintf(stderr, "Error: Failed to reconstruct Huffman tree.\n");
        fclose(in);
        fclose(out);
        return -1;
    }

    uint64_t decoded = 0;
    while (decoded < total_bytes) {
        Node *curr = root;
        while (curr->left || curr->right) {
            int bit = bitstream_read_bit(&bs);
            if (bit < 0) {
                fprintf(stderr, "Error: Unexpected end of bitstream.\n");
                tree_free(root);
                fclose(in);
                fclose(out);
                return -1;
            }
            curr = (bit == 0) ? curr->left : curr->right;
        }
        fputc(curr->symbol, out);
        decoded++;
    }

    printf("Restored %llu bytes successfully.\n", (unsigned long long)decoded);

    tree_free(root);
    fclose(in);
    fclose(out);
    return 0;
}

/* =========================================================================
 * MAIN ENTRY POINT
 * ========================================================================= */

int main(int argc, char *argv[]) {
    if (argc != 4) {
        fprintf(stderr, "Usage:\n");
        fprintf(stderr, "  Compress   : %s c <input> <output>\n", argv[0]);
        fprintf(stderr, "  Decompress : %s d <input> <output>\n", argv[0]);
        return EXIT_FAILURE;
    }

    if (strcmp(argv[1], "c") == 0) {
        return compress_file(argv[2], argv[3]) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
    } else if (strcmp(argv[1], "d") == 0) {
        return decompress_file(argv[2], argv[3]) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
    } else {
        fprintf(stderr, "Unknown mode '%s'. Use 'c' or 'd'.\n", argv[1]);
        return EXIT_FAILURE;
    }
}
