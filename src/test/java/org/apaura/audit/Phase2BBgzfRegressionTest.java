package org.apaura.audit;

import org.apaura.io.BgzfInputStream;
import org.apaura.io.BamLiteReader;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.zip.CRC32;
import java.util.zip.Deflater;
import static org.junit.jupiter.api.Assertions.*;

class Phase2BBgzfRegressionTest {
    @TempDir Path tmp;
    private static final byte[] A={1,2,3};
    private static final byte[] B={4,5,6};
    private static final byte[] EMPTY={};
    private static byte[] join(byte[]... parts) throws IOException {
        ByteArrayOutputStream out=new ByteArrayOutputStream();
        for(byte[] p:parts) out.write(p);
        return out.toByteArray();
    }
    // Independent BGZF fixture encoder: raw deflate, BC/BSIZE and gzip trailer.
    private static byte[] block(byte[] data) {
        Deflater d=new Deflater(Deflater.DEFAULT_COMPRESSION,true);
        byte[] compressed;
        try {
            d.setInput(data); d.finish();
            ByteArrayOutputStream out=new ByteArrayOutputStream();
            byte[] buf=new byte[8192];
            while(!d.finished()) {
                int n=d.deflate(buf);
                if(n<=0 && !d.finished()) throw new IllegalStateException("fixture deflate stalled");
                out.write(buf,0,n);
            }
            compressed=out.toByteArray();
        } finally { d.end(); }
        int size=18+compressed.length+8;
        if(size>65536 || data.length>65536) throw new IllegalArgumentException("fixture too big");
        CRC32 crc=new CRC32(); crc.update(data);
        ByteBuffer b=ByteBuffer.allocate(size).order(ByteOrder.LITTLE_ENDIAN);
        b.put(new byte[]{31,(byte)139,8,4,0,0,0,0,0,(byte)255});
        b.putShort((short)6).put((byte)'B').put((byte)'C').putShort((short)2);
        b.putShort((short)(size-1)).put(compressed);
        b.putInt((int)crc.getValue()).putInt(data.length);
        return b.array();
    }
    private static BgzfInputStream open(byte[] bytes) {
        return new BgzfInputStream(new ByteArrayInputStream(bytes));
    }
    private static byte[] readAll(byte[] bytes,boolean single) throws IOException {
        try(BgzfInputStream in=open(bytes); ByteArrayOutputStream out=new ByteArrayOutputStream()) {
            if(single) {
                for(int v;(v=in.read())!=-1;) out.write(v);
            } else {
                byte[] buf=new byte[8192];
                for(int n;(n=in.read(buf,0,buf.length))!=-1;) {
                    assertTrue(n>0,"positive-length read must make progress");
                    out.write(buf,0,n);
                }
            }
            assertEquals(-1,in.read());
            return out.toByteArray();
        }
    }
    @Test void singleByteReadContinuesPastEmptyMember() throws Exception {
        assertArrayEquals(join(A,B),readAll(join(block(A),block(EMPTY),block(B),block(EMPTY)),true));
    }
    @Test void bulkReadContinuesPastEmptyMember() throws Exception {
        assertArrayEquals(join(A,B),readAll(join(block(A),block(EMPTY),block(B),block(EMPTY)),false));
    }
    @Test void leadingAndConsecutiveEmptyMembersAreSkipped() throws Exception {
        byte[] input=join(block(EMPTY),block(EMPTY),block(A),block(EMPTY),block(EMPTY),block(B),block(EMPTY));
        assertArrayEquals(join(A,B),readAll(input,false));
        assertArrayEquals(join(A,B),readAll(input,true));
    }
    private static byte[] bamHeader() {
        ByteBuffer b=ByteBuffer.allocate(25).order(ByteOrder.LITTLE_ENDIAN);
        b.put(new byte[]{'B','A','M',1}).putInt(0).putInt(1).putInt(5);
        b.put(new byte[]{'c','h','r','1',0}).putInt(1000);
        return b.array();
    }
    private static byte[] bamRecord(int pos,byte name) {
        // One mapped 1M alignment, one base, no optional tags.
        ByteBuffer b=ByteBuffer.allocate(44).order(ByteOrder.LITTLE_ENDIAN);
        b.putInt(40).putInt(0).putInt(pos);
        b.putInt((4681<<16)|(60<<8)|2).putInt(1).putInt(1);
        b.putInt(-1).putInt(-1).putInt(0);
        b.put(name).put((byte)0).putInt(16).put((byte)0x10).put((byte)30);
        return b.array();
    }
    @Test void bamRetainsBothRecordsAcrossEmptyMember() throws Exception {
        Path f=tmp.resolve("intermediate-empty.bam");
        Files.write(f,join(block(join(bamHeader(),bamRecord(100,(byte)'a'))),
            block(EMPTY),block(bamRecord(200,(byte)'b')),block(EMPTY)));
        try(BamLiteReader reader=new BamLiteReader(f.toString())) {
            assertNotNull(reader.next());
            assertNotNull(reader.next(),"second BAM alignment must not disappear");
            assertNull(reader.next());
        }
        // Also split a single record across BGZF block boundaries.
        byte[] r=bamRecord(200,(byte)'b');
        Files.write(f,join(block(join(bamHeader(),Arrays.copyOfRange(r,0,11))),
            block(EMPTY),block(Arrays.copyOfRange(r,11,r.length)),block(EMPTY)));
        try(BamLiteReader reader=new BamLiteReader(f.toString())) {
            assertNotNull(reader.next()); assertNull(reader.next());
        }
    }
    @Test void badDataCrcIsRejected() {
        byte[] bad=block(A); bad[bad.length-8]^=1;
        assertThrows(IOException.class,()->readAll(bad,false));
    }
    @Test void badEmptyMemberCrcIsRejected() {
        byte[] bad=block(EMPTY); bad[bad.length-8]^=1;
        assertThrows(IOException.class,()->readAll(bad,true));
    }
    @Test void falseZeroSizeIsRejected() {
        byte[] bad=block(A); Arrays.fill(bad,bad.length-4,bad.length,(byte)0);
        assertThrows(IOException.class,()->readAll(bad,false));
    }
    @Test void invalidCompressionMethodIsRejected() {
        byte[] bad=block(A); bad[2]=0;
        assertThrows(IOException.class,()->readAll(bad,false));
    }
    @Test void oversizedDeclaredLengthIsRejected() {
        byte[] bad=block(A); Arrays.fill(bad,bad.length-4,bad.length,(byte)0xff);
        assertThrows(IOException.class,()->readAll(bad,false));
    }
    @Test void positiveControlNormalMultipleMembers() throws Exception {
        byte[] input=join(block(A),block(B),block(EMPTY));
        assertArrayEquals(join(A,B),readAll(input,false));
        assertArrayEquals(join(A,B),readAll(input,true));
    }
    @Test void positiveControlTruncatedMemberFails() {
        byte[] data=block(A);
        assertThrows(IOException.class,()->readAll(Arrays.copyOf(data,data.length-2),false));
    }
    @Test void positiveControlMaximumUncompressedBlock() throws Exception {
        byte[] large=new byte[65536]; Arrays.fill(large,(byte)7);
        assertArrayEquals(large,readAll(join(block(large),block(EMPTY)),false));
    }
}
