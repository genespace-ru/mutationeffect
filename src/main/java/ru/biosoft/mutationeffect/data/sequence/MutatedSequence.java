package ru.biosoft.mutationeffect.data.sequence;

import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.data.coord_mapping.CoordinateMapping;
import ru.biosoft.mutationeffect.data.coord_mapping.MappingByVariantInv;

@Deprecated
//Use AltSequence.class
public class MutatedSequence implements Sequence {
	private Sequence refSeq;
	private CoordinateMapping alt2ref;
	public MutatedSequence(Sequence refSeq, Variant v)
	{
		this.refSeq = refSeq;
		alt2ref = new MappingByVariantInv(v, refSeq.length());
	}

	@Override
	public String name() {
		return refSeq.name();
	}

	@Override
	public int length() {
		return alt2ref.getInputBounds().getLength();
	}

	@Override
	public byte get(int altPos) {
		int refPos = alt2ref.get(altPos);
		return refSeq.get(refPos);
	}

}
