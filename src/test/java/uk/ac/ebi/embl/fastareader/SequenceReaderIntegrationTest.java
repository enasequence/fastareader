/*
 * Copyright 2026 EMBL - European Bioinformatics Institute
 * Licensed under the Apache License, Version 2.0 (the "License"); you may not use this
 * file except in compliance with the License. You may obtain a copy of the License at
 * http://www.apache.org/licenses/LICENSE-2.0
 * Unless required by applicable law or agreed to in writing, software distributed under the
 * License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR
 * CONDITIONS OF ANY KIND, either express or implied. See the License for the
 * specific language governing permissions and limitations under the License.
 */
package uk.ac.ebi.embl.fastareader;

import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assertions.assertEquals;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Random;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import uk.ac.ebi.embl.fastareader.exception.SequenceFileException;
import uk.ac.ebi.embl.fastareader.sequenceutils.GapRegion;

public class SequenceReaderIntegrationTest {

    @Test
    void doesNotTolerateEmptyFile() throws IOException {
        File sequenceFile = TestResources.file("sequence", "emptyfile.txt");

        assertThrows(SequenceFileException.class, () -> new SequenceReader(sequenceFile));
    }

    @Test
    void doesNotTolerateAnythingExceptSequenceAlphabetInFile() throws IOException {
        File sequenceFile = TestResources.file("sequence", "malformed_example.txt");

        assertThrows(SequenceFileException.class, () -> new SequenceReader(sequenceFile));
    }

    @Test
    void countsOnlyNsSequenceCorrectly() throws IOException, SequenceFileException {
        File sequenceFile = TestResources.file("sequence", "only_ns_example.txt");
        try (SequenceReader service = new SequenceReader(sequenceFile)) {

            SequenceStats sequence = service.getStats();
            assertEquals(43, sequence.leadingNsCount(), "leading Ns");
            assertEquals(43, sequence.trailingNsCount(), "trailing Ns");
            assertEquals(43, sequence.baseCount().get('N'), "total Ns");
        }
    }

    @Test
    void proccessingSequenceWithCarriageReturnsCorrectly() throws IOException, SequenceFileException {
        File sequenceFile = TestResources.file("sequence", "example_with_carriage_return_char.txt");
        try (SequenceReader service = new SequenceReader(sequenceFile)) {

            SequenceStats sequence = service.getStats();

            // From the sample file above:
            assertEquals(9, sequence.leadingNsCount(), "leading Ns");
            assertEquals(1, sequence.trailingNsCount(), "trailing Ns");

            String sequence1StartSlice =
                    service.getSequenceSliceString(1, 11, SequenceRangeOption.WITHOUT_EDGE_N_BASES);
            assertEquals("CCCGGCGCGGG", sequence1StartSlice);

            String sequence1EndSlice = service.getSequenceSliceString(
                    sequence.totalBasesWithoutNBases() - 9,
                    sequence.totalBasesWithoutNBases(),
                    SequenceRangeOption.WITHOUT_EDGE_N_BASES);
            assertEquals("AAAAAAAAAA", sequence1EndSlice);

            String sequence1withoutNbases = service.getSequenceSliceString(
                    1, sequence.totalBasesWithoutNBases(), SequenceRangeOption.WITHOUT_EDGE_N_BASES);
            assertEquals(
                    "CCCGGCGCGGGCAAGAAGCTGCCGCGTCTGCCCAAGTGTGCCCGCTGCCGCAACCACGGC"
                            + "TACTCCTCGCCGCTGAAGGGGCACAAGCGGTTCTGCATGTGGCGGGACTGCCAGTGCAAG"
                            + "AAGTGCAGCCTGATCCGCCGAGCGGCAGGGGTGATGGCCGTGCAGGTTGCACTGAGGAGG"
                            + "ATGTGTTTGTAGTGGTTCCTCGTAGGCTCCAGACGTTTTCTCCTCGTATCGCCAAATTAA"
                            + "CGCGTTTTGCATATTACAGTTGAGTGCCTCGACTTAGATTGCAATATAAGCGGCCAGCAA"
                            + "ACAAGTCTCAAAAAAAAGTTACGTGCGTTTCTGCGAGTGTTATTTTGTTAAGAACGGCTC"
                            + "ACAGTGTCCTCTTCCTGTGTTACAGAAGCCAACCTGAAATGAAACTAGTCTGGAAAAATT"
                            + "CATTGTTCTCTGTAGTTGCAGCTGTACCTGAAATAAAAATGTTATTGATGACTGAAAAAA"
                            + "AAAAAAAAAAAA",
                    sequence1withoutNbases);
        }
    }

    @Test
    void gettingSequenceSliceAsStringReturnsCorrectly() throws IOException, SequenceFileException {
        File sequenceFile = TestResources.file("sequence", "example.txt");
        try (SequenceReader service = new SequenceReader(sequenceFile)) {

            SequenceStats sequence = service.getStats();

            // From the sample file above:
            assertEquals(2, sequence.leadingNsCount(), "ID1 leading Ns");
            assertEquals(2, sequence.trailingNsCount(), "ID1 trailing Ns");

            String sequence1 =
                    service.getSequenceSliceString(1, sequence.totalBases(), SequenceRangeOption.WHOLE_SEQUENCE);
            assertEquals("NNACACGTTTNN", sequence1);
            assertEquals(List.of(new GapRegion(1, 2), new GapRegion(11, 12)), service.getGapRegions());
            assertEquals(List.of(new GapRegion(11, 12)), service.getGapRegions(3, 12));

            String sequence1withoutNbases = service.getSequenceSliceString(
                    1, sequence.totalBasesWithoutNBases(), SequenceRangeOption.WITHOUT_EDGE_N_BASES);
            assertEquals("ACACGTTT", sequence1withoutNbases);
        }
    }

    @Test
    void gettingSequenceViaReaderGivesCorrectResult() throws IOException, SequenceFileException {
        File sequenceFile = TestResources.file("sequence", "example.txt");
        try (SequenceReader service = new SequenceReader(sequenceFile)) {

            SequenceStats sequence = service.getStats();

            // stream whole sequence with the reader
            String streamedSequence;
            try (java.io.Reader r =
                    service.getSequenceSliceReader(1, sequence.totalBases(), SequenceRangeOption.WHOLE_SEQUENCE)) {
                StringBuilder sb = new StringBuilder();
                char[] cbuf = new char[8192];
                int n;
                while ((n = r.read(cbuf)) != -1) {
                    sb.append(cbuf, 0, n);
                }
                streamedSequence = sb.toString();
            }
            // compare
            assertEquals("NNACACGTTTNN", streamedSequence);

            // stream whole sequence with the reader
            String streamedSequenceWithoutNbases;
            try (java.io.Reader r = service.getSequenceSliceReader(
                    1, sequence.totalBasesWithoutNBases(), SequenceRangeOption.WITHOUT_EDGE_N_BASES)) {
                StringBuilder sb = new StringBuilder();
                char[] cbuf = new char[8192];
                int n;
                while ((n = r.read(cbuf)) != -1) {
                    sb.append(cbuf, 0, n);
                }
                streamedSequenceWithoutNbases = sb.toString();
            }
            // compare
            assertEquals("ACACGTTT", streamedSequenceWithoutNbases);
        }
    }

    @Test
    void gettingStringAsAStringVsStreamProducesSameResultSlices() throws IOException, SequenceFileException {
        File sequenceFile = TestResources.file("sequence", "example.txt");
        try (SequenceReader service = new SequenceReader(sequenceFile)) {

            SequenceStats sequenceInfo = service.getStats();

            for (long end = 2; end <= sequenceInfo.totalBases(); end++) {
                // get slice as string
                String sequence = service.getSequenceSliceString(1, end, SequenceRangeOption.WHOLE_SEQUENCE);
                // stream sequence with the reader
                String streamedSequence;
                try (java.io.Reader r = service.getSequenceSliceReader(1, end, SequenceRangeOption.WHOLE_SEQUENCE)) {
                    StringBuilder sb = new StringBuilder();
                    char[] cbuf = new char[8192];
                    int n;
                    while ((n = r.read(cbuf)) != -1) {
                        sb.append(cbuf, 0, n);
                    }
                    streamedSequence = sb.toString();
                }
                // compare
                assertEquals(sequence, streamedSequence);
            }
        }
    }

    @Test
    void sliceStringIsCorrectForSmallAndMultiChunkSlices(@TempDir Path tmp) throws IOException, SequenceFileException {
        // > 2 x 4 MB of bytes, so whole-sequence slices need several read chunks
        final int totalBases = 9_000_000;
        final int lineLength = 60;
        final String bases = "ACGTacgtN";
        Random random = new Random(42);

        StringBuilder expected = new StringBuilder(totalBases);
        StringBuilder file = new StringBuilder(totalBases + totalBases / lineLength * 2 + 2);
        for (int i = 0; i < totalBases; i++) {
            // keep the edges non-N so WHOLE_SEQUENCE and edge-N handling don't interact with the test
            char c = (i == 0 || i == totalBases - 1) ? 'a' : bases.charAt(random.nextInt(bases.length()));
            expected.append(Character.toUpperCase(c));
            file.append(c);
            if ((i + 1) % lineLength == 0) file.append(i % 2 == 0 ? "\n" : "\r\n");
        }
        Path sequenceFile = tmp.resolve("large.txt");
        Files.write(sequenceFile, file.toString().getBytes(StandardCharsets.US_ASCII));

        try (SequenceReader service = new SequenceReader(sequenceFile.toFile())) {
            assertEquals(totalBases, service.getStats().totalBases());

            // 4 MB in file bytes is ~4.06M bases once EOLs are accounted for; straddle it widely
            long chunkBoundaryBase = 4L * 1024 * 1024 * lineLength / (lineLength + 2);
            long[][] slices = {
                {1, 1},
                {totalBases, totalBases},
                {1, lineLength},
                {lineLength - 1, lineLength + 2},
                {1_000, 2_500},
                {chunkBoundaryBase - 100_000, chunkBoundaryBase + 100_000},
                {1, totalBases},
            };
            for (long[] s : slices) {
                assertEquals(
                        expected.substring((int) s[0] - 1, (int) s[1]),
                        service.getSequenceSliceString(s[0], s[1], SequenceRangeOption.WHOLE_SEQUENCE),
                        "slice " + s[0] + ".." + s[1]);
            }
        }
    }
}
