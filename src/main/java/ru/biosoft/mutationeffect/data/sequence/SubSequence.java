package ru.biosoft.mutationeffect.data.sequence;

import ru.biosoft.mutationeffect.data.Interval;

public class SubSequence implements Sequence {
	
	private Sequence source;
	private Interval region;
	public SubSequence(Sequence source, Interval region)
	{
		this.source = source;
		this.region = region;
		source.checkBounds(region.from);
		source.checkBounds(region.to);
	}
	
	@Override
	public String name() {
		return source.name();
	}

	@Override
	public int length() {
		return region.getLength();
	}

	@Override
	public byte get(int pos) {
		checkBounds(pos);
		return source.get(pos + region.from);
	}

}
